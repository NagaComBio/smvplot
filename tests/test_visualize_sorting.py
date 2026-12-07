
import os
import sys
import unittest

# Make the package importable without installation
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from smvplot.visualize import sort_reads_by_variant, pack_annotation_levels


class MockReferenceBuffer:
    def __init__(self, data):
        self.data = data

    def __getitem__(self, pos):
        return self.data.get(pos, 'N')


def order_to_names(order, read_names):
    return [read_names[i] for i in order]


class TestSorting(unittest.TestCase):
    def setUp(self):
        self.region_center = 100
        # Ref: ... A C G T ...  (at 100 is C)
        self.ref_data = {99: 'A', 100: 'C', 101: 'G', 102: 'T'}
        self.reference_buffer = MockReferenceBuffer(self.ref_data)

    def _match_cigar(self, length=3, start=99):
        return [('M', start + k, k) for k in range(length)]

    def test_snv_sorting(self):
        # Ref: C, Alt: T
        cigars = [self._match_cigar(), self._match_cigar()]
        sequences = ["ACG", "ATG"]
        read_names = ["read_ref", "read_var"]

        order = sort_reads_by_variant(cigars, sequences, self.region_center,
                                      'C', 'T', self.reference_buffer)
        # Expect the variant read first
        self.assertEqual(order_to_names(order, read_names), ["read_var", "read_ref"])

    def test_snv_groups_all_nonref_bases_together(self):
        # Point #1: all non-reference bases should cluster, grouped by base.
        # Alt is T. Reads carry: ref C, alt T, other-nonref A, other-nonref A, other-nonref G.
        cigars = [self._match_cigar() for _ in range(5)]
        #            center base:  C      T      A      A      G
        sequences = ["ACG", "ATG", "AAG", "AAG", "AGG"]
        read_names = ["ref", "alt", "a1", "a2", "g1"]

        order = sort_reads_by_variant(cigars, sequences, self.region_center,
                                      'C', 'T', self.reference_buffer)
        names = order_to_names(order, read_names)

        # Alt first
        self.assertEqual(names[0], "alt")
        # Reference last (among covering reads)
        self.assertEqual(names[-1], "ref")
        # The two A-reads must be adjacent (grouped), and the G-read grouped by itself
        self.assertEqual(sorted(names[1:4]), ["a1", "a2", "g1"])
        a_positions = [names.index("a1"), names.index("a2")]
        self.assertEqual(abs(a_positions[0] - a_positions[1]), 1)

    def test_mnv_sorting(self):
        # Ref: CG, Alt: TA
        cigars = [self._match_cigar(4), self._match_cigar(4), self._match_cigar(4)]
        sequences = ["ACGT", "ATAT", "ATGT"]  # ref, var, mixed
        read_names = ["read_ref", "read_var", "read_mixed"]

        order = sort_reads_by_variant(cigars, sequences, self.region_center,
                                      'CG', 'TA', self.reference_buffer)
        # Variant (exact alt substring) must come first
        self.assertEqual(order_to_names(order, read_names)[0], "read_var")

    def test_indel_sorted_by_length(self):
        # Point #2: deletion reads at center+1 grouped by indel length.
        # ref_base/alt_base lengths differ -> indel mode.
        # Build reads with deletions of length 1, 3, 1 starting at center+1 (pos 101).
        def del_read(del_len):
            cig = [('M', 100, 0)]
            for k in range(del_len):
                cig.append(('D', 101 + k, 0))
            cig.append(('M', 101 + del_len, 1))
            return cig

        ref_read = self._match_cigar(4)  # spans the site, no indel

        cigars = [del_read(1), ref_read, del_read(3), del_read(1)]
        sequences = ["XX", "ACGT", "XX", "XX"]
        read_names = ["del1_a", "ref", "del3", "del1_b"]

        order = sort_reads_by_variant(cigars, sequences, self.region_center,
                                      'CA', 'C', self.reference_buffer)
        names = order_to_names(order, read_names)

        # All indel reads come before the reference read
        self.assertLess(names.index("del1_a"), names.index("ref"))
        self.assertLess(names.index("del3"), names.index("ref"))
        # Same-length deletions cluster together (both len-1 reads adjacent)
        self.assertEqual(abs(names.index("del1_a") - names.index("del1_b")), 1)

    def test_no_reads(self):
        # Empty input must not crash and returns an empty ordering.
        self.assertEqual(
            sort_reads_by_variant([], [], self.region_center, 'C', 'T', self.reference_buffer),
            [],
        )


class TestAnnotationPacking(unittest.TestCase):
    def test_non_overlapping_share_one_level(self):
        # Three disjoint segments should all sit on level 0.
        anns = [["E1", 100, 150], ["E2", 200, 250], ["E3", 300, 350]]
        self.assertEqual(pack_annotation_levels(anns), [0, 0, 0])

    def test_overlap_pushed_to_next_level(self):
        # E2 overlaps E1 -> level 1; E3 starts after E1 ends -> back to level 0.
        anns = [["E1", 1010, 1050], ["E2", 1040, 1090], ["E3", 1100, 1150]]
        self.assertEqual(pack_annotation_levels(anns), [0, 1, 0])

    def test_three_way_overlap_uses_three_levels(self):
        # All three mutually overlap -> three distinct levels.
        anns = [["A", 100, 200], ["B", 150, 250], ["C", 180, 300]]
        self.assertEqual(pack_annotation_levels(anns), [0, 1, 2])

    def test_adjacent_segments_not_overlapping(self):
        # Touching end/start (end+1 == next start) do not count as overlap.
        anns = [["A", 100, 150], ["B", 151, 200]]
        self.assertEqual(pack_annotation_levels(anns), [0, 0])

    def test_shared_coordinate_counts_as_overlap(self):
        # Sharing a coordinate (next start == prev end) overlaps -> new level.
        anns = [["A", 100, 150], ["B", 150, 200]]
        self.assertEqual(pack_annotation_levels(anns), [0, 1])

    def test_levels_follow_input_order(self):
        # Returned levels line up with the input order, not sorted order.
        anns = [["late", 300, 400], ["early", 100, 200], ["mid_overlap", 120, 350]]
        levels = pack_annotation_levels(anns)
        # early (100-200) placed first on level 0; mid_overlap overlaps it -> level 1;
        # late (300-400) overlaps mid_overlap but not early -> level 0.
        self.assertEqual(levels, [0, 0, 1])

    def test_empty(self):
        self.assertEqual(pack_annotation_levels([]), [])


if __name__ == '__main__':
    unittest.main()
