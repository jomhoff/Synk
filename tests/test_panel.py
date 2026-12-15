import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from synk_panel import Anchor, load_anchors, scaffold_layout, sequence_lengths, _load_manifest
import synk


class PanelTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def table(self, text, name="table.tsv"):
        p = self.root / name
        p.write_text(text)
        return p

    def test_comments_single_copy_and_duplicate_rejection(self):
        p = self.table("# compleasm version 0.2.8\n# lineage aves_odb12\n"
                       "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\n"
                       "a\tComplete\tx\t0\t10\t+\n"
                       "b\tComplete\tx\t20\t30\t+\n"
                       "b\tComplete\ty\t20\t30\t-\n"
                       "c\tDuplicated\tx\t40\t50\t+\n"
                       "d\tMissing\n")
        anchors, stats = load_anchors(p)
        self.assertEqual(set(anchors), {"a"})
        self.assertEqual(anchors["a"].start, 0)
        self.assertEqual(stats["markers_in_table"], 4)
        self.assertEqual(stats["nonunique_markers"], 1)

    def test_raw_compleasm_and_coordinate_conversion(self):
        p = self.table("Gene\tStatus\tSequence\tGene Start\tGene End\tStrand\n"
                       "a\tSingle\tx\t1\t10\t-\n"
                       "b\tFragmented\tx\t11\t12\t+\n")
        anchors, _ = load_anchors(p, "one-based-closed")
        self.assertEqual(anchors["a"], Anchor("a", "x", 0, 10, "-"))
        with self.assertRaises(ValueError):
            load_anchors(p, "guess")

    def test_invalid_complete_coordinates_fail_instead_of_skipping(self):
        p = self.table("Gene\tStatus\tSequence\tGene Start\tGene End\n"
                       "a\tSingle\tx\t10\t5\n")
        with self.assertRaises(ValueError):
            load_anchors(p)

    def test_legacy_merge_excludes_duplicate_markers_and_reads_comments(self):
        a = self.table("# header comment\n# Busco id\tStatus\tSequence\tGene Start\tGene End\n"
                       "a\tComplete\tx\t0\t10\n"
                       "b\tComplete\tx\t10\t20\n"
                       "b\tComplete\ty\t10\t20\n", "a.tsv")
        b = self.table("Gene\tStatus\tSequence\tGene Start\tGene End\n"
                       "a\tSingle\tz\t30\t40\n"
                       "b\tSingle\tz\t50\t60\n", "b.tsv")
        out = self.root / "merged.tsv"
        synk.merge_busco(a, b, out)
        self.assertEqual(out.read_text().splitlines()[1:], ["x\t0\t10\tz\t30\t40\tplaceholder"])

    def test_display_reorientation_preserves_original_coordinates(self):
        ref = {str(i): Anchor(str(i), "chr1", i*10, i*10+5, "+") for i in range(3)}
        query = {str(i): Anchor(str(i), "scaffold", (3-i)*10, (3-i)*10+5, "-") for i in range(3)}
        before = dict(query)
        layout = scaffold_layout(query, ref, {"scaffold": 100, "short": 5}, ["chr1"], 10, 20)
        self.assertEqual(len(layout), 1)
        self.assertTrue(layout[0]["display_reverse"])
        self.assertEqual(query, before)
        self.assertEqual(layout[0]["shared_anchors"], 3)

    def test_fasta_lengths_and_duplicate_header_validation(self):
        p = self.table(">a\nAC\nGT\n>b\nA\n", "genome.fa")
        self.assertEqual(sequence_lengths(p), {"a": 4, "b": 1})
        p.write_text(">a\nAC\n>a\nGT\n")
        with self.assertRaises(ValueError):
            sequence_lengths(p)

    def test_mixed_lineages_and_colliding_output_names_fail(self):
        rows = [dict(name="a", fasta="a.fa", busco="a.tsv", lineage="aves_odb12"),
                dict(name="b", fasta="b.fa", busco="b.tsv", lineage="aves_odb10")]
        p = self.root / "manifest.json"
        p.write_text(json.dumps(dict(assemblies=rows)))
        with self.assertRaisesRegex(ValueError, "Mixed marker"):
            _load_manifest(p, "a")
        rows[1].update(name="a", lineage="aves_odb12")
        p.write_text(json.dumps(dict(assemblies=rows)))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            _load_manifest(p, "a")


if __name__ == "__main__":
    unittest.main()
