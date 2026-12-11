"""Minimizer and super-mer module: step 1, minimizer computation."""

from collections.abc import Iterable, Iterator
from itertools import chain
from pathlib import Path
from contextlib import ExitStack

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
    records: Iterable[tuple[int, int, int]],
    k: int,
    m: int,
    max_gap: int = 0,
) -> Iterator[tuple[int, int, int]]:
    """Yield (supermer_bits, length_in_bases, minimizer_bits).

    Input: (read_id, position, forward_bits), in read order.
    Positions must increase within each read, with each read
    contiguous in the input stream.

    Only overlapping k-mers may merge. Gap-aware mode
    assumes skipped windows are eligible for recovery.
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

            # Validate overlapping sequence
            overlap_mask = (1 << (2 * (k - distance))) - 1

            if (previous_forward & overlap_mask) != (
                forward >> (2 * distance)
            ):
                raise ValueError("Inconsistent overlapping k-mers")

            # Append new bases
            new_mask = (1 << (2 * distance)) - 1

            current_bits = (
                (current_bits << (2 * distance))
                | (forward & new_mask)
            )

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

def allocate_bin(supermer_bits: int, length: int, prefix_bits: int = 6) -> int:
    """Return the bin ID using the first prefix_bits of a super-mer."""
    if not 1 <= prefix_bits <= 2 * length:
        raise ValueError("prefix_bits must be between 1 and 2 * length")
    if not 0 <= supermer_bits < (1 << (2 * length)):
        raise ValueError("Encoded super-mer does not fit in 2 * length bits")

    shift = 2 * length - prefix_bits
    return supermer_bits >> shift

def stream_supermers(batches, k=21, m=9, max_gap=0):
    """Yield complete 2-bit encoded super-mers as binary strings."""

    records = chain.from_iterable(batches)

    for bits, length, _ in build_supermers(
        records, k, m, max_gap
    ):
        yield format(bits, f"0{2 * length}b")

def write_bin_files(supermers, output_dir, prefix_bits=6):

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=False)

    paths = {}
    handles = {}

    with ExitStack() as stack:

        for encoded in supermers:

            bin_id = allocate_bin(
                int(encoded, 2),
                len(encoded) // 2,
                prefix_bits
            )

            if bin_id not in handles:
                path = output_dir / f"bin_{bin_id:03d}.txt"

                paths[bin_id] = path

                handles[bin_id] = stack.enter_context(
                    path.open("x", encoding="ascii")
                )

            handles[bin_id].write(encoded + "\n")

    return dict(sorted(paths.items()))

def process_syncmers(
    batches,
    *,
    k=21,
    m=9,
    max_gap=0,
    prefix_bits=6,
    bin_files=False,
    output_dir=None
):
    if not 1 <= m <= k:
        raise ValueError("Require 1 <= m <= k")

    if not 0 <= max_gap <= max(0, k - 2):
        raise ValueError("Invalid max_gap")

    if not 1 <= prefix_bits <= 2 * k:
        raise ValueError("Invalid prefix_bits")

    supermers = stream_supermers(
        batches, k, m, max_gap
    )

    if not bin_files:
        return supermers

    if output_dir is None:
        raise ValueError("output_dir is required")

    return write_bin_files(
        supermers, output_dir, prefix_bits
    )


if __name__ == "__main__":

    # (read_id, position, forward_bits)
    syncmer_batches = [
        [
            (1, 0, 48888725975),
            (1, 1, 195554903902),
            (1, 3, 3128878462433),
        ]
    ]

    # supermers = process_syncmers(
    #     syncmer_batches,
    #     k=21,
    #     m=9,
    #     max_gap=0,
    #     bin_files=False
    # )

    # for supermer in supermers:
    #     print(supermer)

    bin_paths = process_syncmers(
        syncmer_batches,
        k=21,
        m=9,
        max_gap=0,
        prefix_bits=6,
        bin_files=True,
        output_dir="test_bins"
    )

    print(bin_paths)