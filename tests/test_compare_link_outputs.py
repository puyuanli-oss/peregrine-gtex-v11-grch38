import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from compare_link_outputs import compare_results


ROOT = Path(__file__).resolve().parents[1]
EQTL = "eQTL/linksDBnumeqtl"
PSYCHIC = "heirarchicalTAD/PSYCHIClinksDB"
CHIA = "chia_pet/linksDBchia"
TAD = "tad/linksDBtad"
HEADER = "enhancer\tgene\ttissue\tnumber_of_eQTL\tassay\n"


class TestCompareLinkOutputs(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.v7 = self.root / "converted_v7"
        self.v11 = self.root / "v11"
        for result in (self.v7, self.v11):
            for filename in (EQTL, PSYCHIC, CHIA, TAD):
                self.write(result, filename, HEADER if filename == EQTL else "")

    def write(self, root, filename, value):
        path = root / filename
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(value, encoding="utf-8")
        return path

    def test_per_assay_deduplication_and_differences(self):
        self.write(self.v7, EQTL, HEADER + "same\tP1\t23\t8\t2\nsame\tP1\t23\t8\t2\nold\tP2\t23\t1\t2\n")
        self.write(self.v11, EQTL, HEADER + "same\tP1\t23\t3\t2\nnew\tP3\t23\t1\t2\n")
        self.write(self.v7, PSYCHIC, "h\tP4\t49\t0.02\t4\n")
        self.write(self.v11, PSYCHIC, "h\tP4\t49\t0.01\t4\n")
        self.write(self.v7, CHIA, "c\tP5\t55\t1\n")
        self.write(self.v11, CHIA, "c\tP5\t56\t1\n")
        differences = io.StringIO()
        assays = compare_results(self.v7, self.v11, sample_limit=1, differences=differences)["assays"]
        eqtl = assays["eQTL"]
        self.assertEqual((eqtl["v7_rows"], eqtl["v7_unique"], eqtl["v11_unique"]), (3, 2, 2))
        self.assertEqual((eqtl["shared"], eqtl["v7_only"], eqtl["v11_only"]), (1, 1, 1))
        self.assertAlmostEqual(eqtl["jaccard"], 1 / 3)
        self.assertEqual(eqtl["difference_examples"]["v11_only"][0]["enhancer_id"], "new")
        self.assertEqual(assays["PSYCHIC"]["jaccard"], 1)
        self.assertEqual(assays["ChIA-PET"]["jaccard"], 0)
        self.assertIsNone(assays["TAD"]["jaccard"])
        self.assertIn("eQTL\tv7_only\told\tP2\t23\t2\n", differences.getvalue())
        self.assertIn("ChIA-PET\tv11_only\tc\tP5\t56\t1\n", differences.getvalue())

    def test_variant_ids_can_differ_in_detail_fallback(self):
        for result, variant in ((self.v7, "1_100_A_G_b37"), (self.v11, "chr1_180_A_G_b38")):
            (result / EQTL).unlink()
            self.write(result, "eQTL/linksDBeqtl", f"shared\tP1\t{variant}\t1e-4\t30\t2\n")
        eqtl = compare_results(self.v7, self.v11)["assays"]["eQTL"]
        self.assertEqual(eqtl["v7_file"], "eQTL/linksDBeqtl")
        self.assertEqual(eqtl["shared"], 1)

    def test_enhancer_map_preserves_cross_release_key(self):
        self.write(self.v7, PSYCHIC, "old\tP1\t49\t0.02\t4\n")
        self.write(self.v11, PSYCHIC, "new\tP1\t49\t0.02\t4\n")
        mapping = self.write(self.root, "map.tsv", "v7_enhancer_id\tv11_enhancer_id\nold\tnew\n")
        assay = compare_results(self.v7, self.v11, enhancer_map=mapping)["assays"]["PSYCHIC"]
        self.assertEqual((assay["v7_remapped_rows"], assay["shared"]), (1, 1))
        self.write(self.v7, TAD, "new\tP2\t65\t3\n")
        with self.assertRaisesRegex(ValueError, "both map to"):
            compare_results(self.v7, self.v11, enhancer_map=mapping)

    def test_missing_or_malformed_result_does_not_replace_report(self):
        self.write(self.v11, TAD, "e\tP1\t65\t1\n")
        report = self.write(self.root, "report.json", "previous report\n")
        differences = self.write(self.root, "diff.tsv", "previous differences\n")
        command = [
            sys.executable, str(ROOT / "compare_link_outputs.py"), str(self.v7), str(self.v11),
            "--json", str(report), "--differences", str(differences),
        ]
        run = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(run.returncode, 1)
        self.assertIn("linksDBtad:1: expected assay 3", run.stderr)
        self.assertEqual(report.read_text(), "previous report\n")
        self.assertEqual(differences.read_text(), "previous differences\n")

        (self.v11 / TAD).unlink()
        run = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(run.returncode, 1)
        self.assertIn("expected tad/linksDBtad", run.stderr)

        self.write(self.v11, TAD, "e\tP1\t65\t3\n")
        run = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(json.loads(report.read_text())["assays"]["TAD"]["v11_only"], 1)
        self.assertIn("TAD\tv11_only\te\tP1\t65\t3", differences.read_text())

    def test_extracted_archive_root_resolves_associations(self):
        archive_root = self.root / "final_grch38"
        archive_root.mkdir()
        self.v7.rename(archive_root / "associations")
        result = compare_results(archive_root, self.v11)
        self.assertEqual(result["v7_results"], str(archive_root / "associations"))
        self.assertEqual(result["assays"]["eQTL"]["shared"], 0)
        summary = archive_root / "associations" / EQTL
        run = subprocess.run([
            sys.executable, str(ROOT / "compare_link_outputs.py"), str(archive_root), str(self.v11),
            "--json", str(summary),
        ], capture_output=True, text=True)
        self.assertEqual(run.returncode, 1)
        self.assertIn("distinct", run.stderr)
        self.assertEqual(summary.read_text(), HEADER)

    def test_cli_rejects_report_target_that_is_an_input(self):
        command = [
            sys.executable, str(ROOT / "compare_link_outputs.py"), str(self.v7), str(self.v11),
            "--json", str(self.v7 / EQTL),
        ]
        run = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(run.returncode, 1)
        self.assertIn("distinct", run.stderr)
        self.assertEqual((self.v7 / EQTL).read_text(), HEADER)


if __name__ == "__main__":
    unittest.main()
