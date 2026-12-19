# AI Usage: consulted AI for bit operations, the use of byte array,
from array import array
from collections import Counter

_COMPLEMENT = str.maketrans("01", "10")

def split_supermer(bits, k):
    # Split into <=31-base fragments, preserving every k-mer window.
    if not 1 <= k <= 31 or len(bits) < 2 * k or len(bits) % 2 or set(bits) - {'0', '1'}:
        raise ValueError('Invalid encoded super-mer or k')
    step = 2 * (32 - k)
    for start in range(0, len(bits) - 2 * k + 1, step):
        yield bits[start:start + 62]


def split_packed_supermer(bits, length, k):
    """Split an integer-encoded super-mer into <=31-base binary fragments."""
    if (not 1 <= k <= 31 or length < k or bits < 0
            or bits >= 1 << (2 * length)):
        raise ValueError('Invalid packed super-mer or k')
    step = 32 - k
    for start in range(0, length - k + 1, step):
        fragment_length = min(31, length - start)
        shift = 2 * (length - start - fragment_length)
        fragment = (bits >> shift) & ((1 << (2 * fragment_length)) - 1)
        yield format(fragment, f'0{2 * fragment_length}b')


def canonical(bits):
    pairs = (bits[i:i + 2] for i in range(len(bits) - 2, -1, -2))
    return min(bits, "".join(pairs).translate(_COMPLEMENT))


class SupermerCQF:
    """Exact 64-bit quotient filter with fixed-size counters."""
    MOD = 1 << 64
    MULT = 0x9E3779B97F4A7C15
    INV = pow(MULT, -1, MOD)

    def __init__(self, k=21, q=16):
        if not 1 <= k <= 31 or not 1 <= q < 64:
            raise ValueError('Invalid k or q')
        self.k = k
        self.r = 64 - q
        self.capacity = 1 << q
        self.size = 0
        self.remainders = array('Q', [0]) * self.capacity
        self.counts = array('Q', [0]) * self.capacity
        self.occupied = bytearray(self.capacity)
        self.continuation = bytearray(self.capacity)
        self.shifted = bytearray(self.capacity)

    def encode(self, bits):
        if not 2 * self.k <= len(bits) <= 62 or len(bits) % 2 or set(bits) - {'0', '1'}:
            raise ValueError('Expected a binary fragment of k to 31 bases')
        fingerprint = int('1' + bits, 2) * self.MULT % self.MOD
        return divmod(fingerprint, 1 << self.r)

    def decode(self, quotient, remainder):
        fingerprint = (quotient << self.r) | remainder
        value = fingerprint * self.INV % self.MOD
        return bin(value)[3:]

    def _run_start(self, quotient):
        # Find the cluster start, then advance through its runs.
        bucket = quotient
        while self.shifted[bucket]:
            bucket = (bucket - 1) % self.capacity
        slot = bucket
        while bucket != quotient:
            slot = (slot + 1) % self.capacity
            while self.continuation[slot]:
                slot = (slot + 1) % self.capacity
            bucket = (bucket + 1) % self.capacity
            while not self.occupied[bucket]:
                bucket = (bucket + 1) % self.capacity
        return slot

    def _find(self, quotient, remainder):
        if not self.occupied[quotient]:
            return None
        slot = self._run_start(quotient)
        while True:
            if self.remainders[slot] == remainder:
                return slot
            slot = (slot + 1) % self.capacity
            if not self.continuation[slot]:
                return None

    def insert(self, bits):
        """Insert one fragment (k to 31 bases)."""
        quotient, remainder = self.encode(bits)
        slot = self._find(quotient, remainder)
        if slot is not None:
            self.counts[slot] += 1
            return
        if self.size >= self.capacity - 1:
            raise OverflowError('Filter full; increase q')

        existing_run = self.occupied[quotient]
        self.occupied[quotient] = 1
        if not self.counts[quotient]:
            self.remainders[quotient] = remainder
            self.counts[quotient] = 1
        else:
            slot = self._run_start(quotient)
            if existing_run:
                # Append to the run; lookup scans unsorted remainders.
                slot = (slot + 1) % self.capacity
                while self.continuation[slot]:
                    slot = (slot + 1) % self.capacity
            count = 1
            continuation = existing_run
            shifted = int(slot != quotient)
            # Shift entries right until an empty physical slot is reached.
            while True:
                self.remainders[slot], remainder = remainder, self.remainders[slot]
                self.counts[slot], count = count, self.counts[slot]
                self.continuation[slot], continuation = continuation, self.continuation[slot]
                self.shifted[slot] = shifted
                if count == 0:
                    break
                shifted = 1
                slot = (slot + 1) % self.capacity
        self.size += 1

    def count(self, bits):
        slot = self._find(*self.encode(bits))
        return 0 if slot is None else self.counts[slot]

    def items(self):
        for quotient in range(self.capacity):
            if not self.occupied[quotient]:
                continue
            slot = self._run_start(quotient)
            while True:
                yield self.decode(quotient, self.remainders[slot]), self.counts[slot]
                slot = (slot + 1) % self.capacity
                if not self.continuation[slot]:
                    break

    def kmer_counts(self):
        result = Counter()
        width = 2 * self.k
        for bits, count in self.items():
            for start in range(0, len(bits) - width + 1, 2):
                result[canonical(bits[start:start + width])] += count
        return result
