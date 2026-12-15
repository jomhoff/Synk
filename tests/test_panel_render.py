import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from synk_panel import run_panel


@unittest.skipUnless(importlib.util.find_spec("matplotlib"), "Matplotlib needed for rendering integration")
class RenderTests(unittest.TestCase):
    def test_panel_artifacts_zero_overlap_and_exported_coordinates(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            for name in ("ref", "query", "missing"):
                (root / (name + ".fa")).write_text(">chr\n" + "A"*100 + "\n")
            header = "Gene\tStatus\tSequence\tGene Start\tGene End\tStrand\n"
            (root/"ref.tsv").write_text(header + "a\tSingle\tchr\t0\t10\t+\nb\tSingle\tchr\t40\t50\t+\n")
            (root/"query.tsv").write_text(header + "a\tSingle\tchr\t70\t80\t-\nb\tSingle\tchr\t20\t30\t-\n")
            (root/"missing.tsv").write_text(header + "a\tMissing\nb\tMissing\n")
            rows = [dict(name=n, fasta=n+".fa", busco=n+".tsv", lineage="aves_odb12")
                    for n in ("ref", "query", "missing")]
            manifest = root/"manifest.json"
            manifest.write_text(json.dumps(dict(assemblies=rows)))
            report = run_panel(manifest, "ref", root/"out", min_scaffold=1, max_scaffolds=10)
            self.assertEqual(report["assemblies"][1]["shared_reference_anchors"], 2)
            self.assertEqual(report["assemblies"][2]["plotted_anchors"], 0)
            self.assertIsNone(report["all_pair_marker_jaccard"][2][2])
            anchors = [json.loads(l) for l in (root/"out/pairwise/query.anchors.jsonl").read_text().splitlines()]
            self.assertEqual(anchors[0]["query_start"], 70)
            for name in ("index.html", "assembly_synteny_overview.pdf", "pairwise_synteny.pdf",
                         "marker_overlap.png", "panel_summary.json", "pairwise/query.svg"):
                self.assertGreater((root/"out"/name).stat().st_size, 0, name)


if __name__ == "__main__":
    unittest.main()
