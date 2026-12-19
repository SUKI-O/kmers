"""Integer-based minimizer and super-mer construction."""
from collections.abc import Iterable, Iterator
from contextlib import ExitStack
from pathlib import Path
from itertools import chain
from shutil import copyfileobj
from struct import Struct

_PACKED_BIN_MAGIC = b"SMB1"
_PACKED_LENGTH = Struct(">I")

def splitmix64(value: int) -> int:
    """Deterministic 64-bit hash for minimizer partitioning."""
    mask = (1 << 64) - 1

    value = (value + 0x9E3779B97F4A7C15) & mask
    value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & mask
    value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & mask

    return value ^ (value >> 31)

def compute_minimizer(kmer_bits: int, k: int, m: int) -> int:
    """Return the smallest canonical m-mer as a 2-bit encoded integer."""
    if not 1 <= m <= k:
        raise ValueError("Require 1 <= m <= k")
    if not 0 <= kmer_bits < (1 << (2 * k)):
        raise ValueError("Encoded k-mer does not fit in 2*k bits")

    mask = (1 << (2 * m)) - 1
    reverse_shift = 2 * (m - 1)
    forward = reverse = 0
    minimizer = mask

    # Rolling encoding adapted from stream_canonical_kmers.py.
    for i in range(k):
        base = (kmer_bits >> (2 * (k - 1 - i))) & 3
        forward = ((forward << 2) | base) & mask
        reverse = (reverse >> 2) | ((base ^ 3) << reverse_shift)

        if i >= m - 1:
            minimizer = min(minimizer, forward, reverse)

    return minimizer


def build_supermers(
    records: Iterable[tuple[str | int, int, int]],
    k: int,
    m: int,
    max_gap: int = 0,
) -> Iterator[tuple[int, int, int]]:
    """Yield (supermer_bits, length_in_bases, minimizer_bits).

    Input: (read_id, position, forward_bits), in read order.
    Positions must increase within each read, with each read contiguous in
    the input stream. Only overlapping k-mers may merge. Gap-aware mode
    assumes skipped windows within a merge are eligible for recovery.
    """
    if not 1 <= m <= k:
        raise ValueError("Require 1 <= m <= k")
    if not 0 <= max_gap <= max(0, k - 2):
        raise ValueError("max_gap must allow at least one overlapping base")

    previous_read = None
    previous_position = 0
    previous_forward = 0
    current_bits = current_length = current_minimizer = 0

    for read_id, position, forward in records:
        if position < 0:
            raise ValueError("Position must be nonnegative")
        minimizer = compute_minimizer(forward, k, m)

        same_read = current_length > 0 and read_id == previous_read
        distance = position - previous_position
        if same_read and distance <= 0:
            raise ValueError("Positions must increase within each read")

        if (same_read and 1 <= distance < k
                and distance - 1 <= max_gap
                and minimizer == current_minimizer):
            # Confirm the suffix of the previous k-mer matches the new prefix.
            overlap_mask = (1 << (2 * (k - distance))) - 1
            if (previous_forward & overlap_mask) != (forward >> (2 * distance)):
                raise ValueError("Inconsistent overlapping k-mers")

            # Append only the new bases, including any bridged gap.
            new_mask = (1 << (2 * distance)) - 1
            current_bits = (current_bits << (2 * distance)) | (forward & new_mask)
            current_length += distance
        else:
            if current_length:
                yield current_bits, current_length, current_minimizer
            current_bits = forward
            current_length = k
            current_minimizer = minimizer

        previous_read = read_id
        previous_position = position
        previous_forward = forward

    if current_length:
        yield current_bits, current_length, current_minimizer


# def allocate_bin(minimizer_bits: int, m: int, prefix_bits: int = 6) -> int:
#     """Assign a bin using the low bits of the canonical minimizer."""
#     if not 1 <= prefix_bits <= 2 * m:
#         raise ValueError("Require 1 <= prefix_bits <= 2*m")
#     if not 0 <= minimizer_bits < (1 << (2 * m)):
#         raise ValueError("Invalid encoded minimizer")
#     return minimizer_bits & ((1 << prefix_bits) - 1)

def allocate_bin(
    minimizer_bits: int,
    m: int,
    prefix_bits: int = 6
) -> int:
    """Assign a bin using the hashed canonical minimizer."""

    if not 1 <= prefix_bits <= 2 * m:
        raise ValueError("Require 1 <= prefix_bits <= 2*m")

    if not 0 <= minimizer_bits < (1 << (2 * m)):
        raise ValueError("Invalid encoded minimizer")

    hashed = splitmix64(minimizer_bits)

    return hashed & ((1 << prefix_bits) - 1)

def stream_supermers(batches, k=21, m=9, max_gap=0):
    """Yield complete 2-bit encoded super-mers as binary strings."""
    for bits, length, _ in build_supermers(chain.from_iterable(batches), k, m, max_gap):
        yield format(bits, f"0{2 * length}b")


def _open_packed_bin(stack, path, append):
    handle = stack.enter_context(path.open("a+b" if append else "x+b"))
    if handle.tell() == 0:
        handle.write(_PACKED_BIN_MAGIC)
    return handle


def write_bin_files(supermers, output_dir, m=9, prefix_bits=6, *, append=False):
    """Write length-prefixed, two-bit packed super-mers to binary bins."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=append)
    paths = {}
    handles = {}
    with ExitStack() as stack:
        for bits, length, minimizer in supermers:
            bin_id = allocate_bin(minimizer, m, prefix_bits)
            if bin_id not in handles:
                path = output_dir / f"bin_{bin_id:03d}.bin"
                paths[bin_id] = path
                handles[bin_id] = _open_packed_bin(stack, path, append)
            byte_width = (2 * length + 7) // 8
            handles[bin_id].write(_PACKED_LENGTH.pack(length))
            handles[bin_id].write(bits.to_bytes(byte_width, "big"))
    return dict(sorted(paths.items()))


def iter_packed_supermers(path):
    """Yield ``(encoded_bases, base_count)`` records from a packed bin."""
    path = Path(path)
    with path.open("rb") as source:
        if source.read(len(_PACKED_BIN_MAGIC)) != _PACKED_BIN_MAGIC:
            raise ValueError(f"Invalid packed super-mer bin header: {path}")
        while header := source.read(_PACKED_LENGTH.size):
            if len(header) != _PACKED_LENGTH.size:
                raise ValueError(f"Truncated packed record length: {path}")
            length = _PACKED_LENGTH.unpack(header)[0]
            if length < 1:
                raise ValueError(f"Invalid packed super-mer length in {path}")
            byte_width = (2 * length + 7) // 8
            encoded = source.read(byte_width)
            if len(encoded) != byte_width:
                raise ValueError(f"Truncated packed super-mer record: {path}")
            bits = int.from_bytes(encoded, "big")
            if bits >= 1 << (2 * length):
                raise ValueError(f"Nonzero padding bits in packed super-mer: {path}")
            yield bits, length


def merge_packed_bins(paths, destination):
    """Merge packed shards into one packed bin without duplicating headers."""
    destination = Path(destination)
    with destination.open("xb") as output:
        output.write(_PACKED_BIN_MAGIC)
        for path in paths:
            with Path(path).open("rb") as source:
                if source.read(len(_PACKED_BIN_MAGIC)) != _PACKED_BIN_MAGIC:
                    raise ValueError(f"Invalid packed super-mer bin header: {path}")
                copyfileobj(source, output, length=1024 * 1024)


def process_syncmers(
    batches: Iterable[Iterable[tuple[int, int, int]]],
    *,
    k: int = 21,
    m: int = 9,
    max_gap: int = 0,
    prefix_bits: int = 6,
    bin_files: bool = False,
    output_dir: str | Path | None = None,
) -> Iterator[str] | dict[int, Path]:
    """Return a super-mer stream or write bin files and return their paths.

    No splitting or CQF insertion occurs here. Input batches must preserve
    read order and positions. Gap-aware mode assumes skipped windows are
    eligible for recovery.
    """
    if not 1 <= m <= k:
        raise ValueError("Require 1 <= m <= k")
    if not 0 <= max_gap <= max(0, k - 2):
        raise ValueError("Invalid max_gap")
    if not 1 <= prefix_bits <= 2 * m:
        raise ValueError("Invalid prefix_bits")

    supermers = stream_supermers(batches, k, m, max_gap)
    if not bin_files:
        return supermers
    if output_dir is None:
        raise ValueError("output_dir is required when bin_files=True")
    return write_bin_files(build_supermers(chain.from_iterable(batches), k, m, max_gap), output_dir, m, prefix_bits)


if __name__ == "__main__":
    # Example read: AAAGTCGACTTTGTAACTCCTGAC (24 bases).
    # Mock closed-syncmer output (k=21, s=11); position 2 is not selected.
    # (read_id, position, forward_bits)
    syncmer_batch = [
        (1, 0, 48888725975),    # AAAGTCGACTTTGTAACTCCT
        (1, 1, 195554903902),   # AAGTCGACTTTGTAACTCCTG
        (1, 3, 3128878462433),  # GTCGACTTTGTAACTCCTGAC
    ]

    k, m = 21, 9
    for max_gap in (0, 1):
        print(f"max_gap = {max_gap}")
        for bits, length, minimizer in build_supermers(syncmer_batch, k, m, max_gap):
            bin_id = allocate_bin(minimizer, m)
            print(f"bits={bits}, length={length}, minimizer={minimizer}, bin={bin_id}")
