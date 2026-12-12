import unittest

from src.stream_canonical_kmers import iter_closed_syncmers


class TestIterClosedSyncmers(unittest.TestCase):
    def test_endpoint_selection_with_ties(self):
        cases = [
            ("ACC", [(0, 5, False)]),  # Minimum only at the left endpoint.
            ("CCA", [(0, 20, False)]),  # Minimum only at the right endpoint.
            ("CAC", []),  # Minimum only in the interior.
            ("CAA", [(0, 16, False)]),  # The right endpoint ties with the interior.
            ("AAA", [(0, 0, False)]),  # Both endpoints tie for the minimum.
        ]
        for seq, expected in cases:
            with self.subTest(seq=seq):
                self.assertEqual(list(iter_closed_syncmers(seq, k=3, s=1)), expected)

    def test_returns_kmer_start_when_right_smer_qualifies(self):
        # The zero-based starts are 1 for CCA and 3 for its rightmost s-mer A.
        self.assertEqual(
            list(iter_closed_syncmers("NCCA", k=3, s=1)),
            [(1, 20, False)],
        )

    def test_canonical_encoding_and_orientation(self):
        cases = [
            ("AA", (0, 0, False)),
            ("TT", (0, 0, True)),
            ("AT", (0, 3, False)),  # Reverse-complement palindrome.
        ]
        for seq, expected in cases:
            with self.subTest(seq=seq):
                self.assertEqual(list(iter_closed_syncmers(seq, k=2, s=1)), [expected])

    def test_ambiguous_base_breaks_windows(self):
        self.assertEqual(
            list(iter_closed_syncmers("TTNTT", k=2, s=1)),
            [(0, 0, True), (3, 0, True)],
        )

    def test_reference_mapping_filter(self):
        cases = [
            ([100, 101, 102], [0, 1]),
            ([None, 100, 101], [1]),
            ([100, 102, 103], [1]),
        ]
        for positions, offsets in cases:
            with self.subTest(positions=positions):
                self.assertEqual(
                    list(iter_closed_syncmers("AAA", k=2, s=1, reference_positions=positions)),
                    [(offset, 0, False) for offset in offsets],
                )

    def test_empty_or_short_input(self):
        for seq in ("", "A"):
            with self.subTest(seq=seq):
                self.assertEqual(list(iter_closed_syncmers(seq, k=2, s=1)), [])

    def test_s_equals_k_selects_every_valid_window(self):
        self.assertEqual(
            list(iter_closed_syncmers("ACT", k=2, s=2)),
            [(0, 1, False), (1, 2, True)],
        )

    def test_invalid_s_raises_when_iterator_is_consumed(self):
        for s in (0, 4):
            with self.subTest(s=s), self.assertRaisesRegex(ValueError, "1 <= s <= k"):
                list(iter_closed_syncmers("ACC", k=3, s=s))
