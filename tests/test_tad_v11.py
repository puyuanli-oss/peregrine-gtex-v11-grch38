import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
TADORDER = ROOT / "code/tad/TADorder.py"
MANIFEST_HEADER = "kind\tsample_id\ttissue\tpath\n"
BOUNDARY = "b1|hg38|chr1:100-121___b2|hg38|chr1:200-221"
LINEAR = "tad1|hg38|chr1:110-211"


class TestTadV11(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.result = self.root / "results"

    def write(self, name, content):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
        return path

    def tadorder(self, *args):
        return subprocess.run(
            [sys.executable, str(TADORDER), str(self.result), *map(str, args)],
            cwd=self.root, capture_output=True, text=True,
        )

    def test_manifest_midpoints_and_explicit_tissues(self):
        boundary = f"chr1\t100\t221\t{BOUNDARY}\t0.8\n"
        self.write("staging/boundary.bed", boundary * 2)
        self.write("staging/linear1.bed", f"chr1\t110\t211\t{LINEAR}\t1\n")
        self.write("staging/linear2.bed", f"chr1\t110\t211\t{LINEAR}\t2\n")
        manifest = self.write("staging/samples.tsv", MANIFEST_HEADER + (
            "btad\tfirst\tT47D\tboundary.bed\n"
            "btad\tsecond\tT47D\tboundary.bed\n"
            "ttad\tfirst\tCaki2\tlinear1.bed\n"
            "ttad\tthird\tLNCap_clone_FGC\tlinear2.bed\n"
        ))
        run = self.tadorder("--samples", manifest)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual((self.result / "bTADorder").read_text(), (
            f"chr1\t110\t211\tfirst::{BOUNDARY}\t0.8|T47D\n"
            f"chr1\t110\t211\tsecond::{BOUNDARY}\t0.8|T47D\n"
        ))
        self.assertEqual((self.result / "tTADorder").read_text(), (
            f"chr1\t110\t211\tfirst::{LINEAR}\t1|Caki2\n"
            f"chr1\t110\t211\tthird::{LINEAR}\t2|LNCap_clone_FGC\n"
        ))

    def test_same_tissue_samples_do_not_create_cross_sample_link(self):
        self.write("boundary.bed", f"chr1\t100\t221\t{BOUNDARY}\t0.8\n")
        self.write("linear.bed", f"chr1\t110\t211\t{LINEAR}\t1\n")
        samples = self.write("samples.tsv", MANIFEST_HEADER + (
            "btad\tfirst\tCaki2\tboundary.bed\n"
            "ttad\tfirst\tCaki2\tlinear.bed\n"
            "ttad\tsecond\tCaki2\tlinear.bed\n"
        ))
        run = self.tadorder("--samples", samples)
        self.assertEqual(run.returncode, 0, run.stderr)
        first, second = (self.result / "tTADorder").read_text().splitlines(keepends=True)
        enhancer_hits = self.write(
            "enhancer_hits", "chr1\t111\t115\tE1\t" + first + "chr1\t112\t115\tE2\t" + second,
        )
        gene_hits = self.write("gene_hits", "chr1\t180\t200\tG1\t" + second)
        spec = importlib.util.spec_from_file_location("tTADlinks", ROOT / "code/tad/tTADlinks.py")
        links = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(links)
        links.panther_mapping = {"G1": "P1"}
        output = self.result / "links"
        links.TADlinks(gene_hits, enhancer_hits, output)
        self.assertEqual(output.read_text(), "E2\tP1\tCaki2\t3\n")

    def test_both_assays_required_and_failed_run_leaves_prior_results(self):
        self.write("boundary.bed", f"chr1\t100\t221\t{BOUNDARY}\t0.8\n")
        samples = self.write("samples.tsv", MANIFEST_HEADER + "btad\tsample1\tCaki2\tboundary.bed\n")
        run = self.tadorder("--samples", samples)
        self.assertEqual(run.returncode, 1)
        self.assertIn("at least one btad and one ttad", run.stderr)

        self.write("results/bTADorder", "previous boundary result\n")
        self.write("results/tTADorder", "previous linear result\n")
        self.write("linear.bed", "invalid record\n")
        samples = self.write("samples.tsv", MANIFEST_HEADER + (
            "btad\tsample1\tCaki2\tboundary.bed\n"
            "ttad\tsample2\tCaki2\tlinear.bed\n"
        ))
        run = self.tadorder("--samples", samples)
        self.assertEqual(run.returncode, 1)
        self.assertIn("linear.bed:1: malformed ttad interval", run.stderr)
        self.assertEqual((self.result / "bTADorder").read_text(), "previous boundary result\n")
        self.assertEqual((self.result / "tTADorder").read_text(), "previous linear result\n")

    def test_default_v7_filenames_keep_legacy_midpoints_and_unprefixed_key(self):
        legacy_boundary = BOUNDARY.replace("hg38", "hg19")
        legacy_linear = LINEAR.replace("hg38", "hg19")
        self.write("tad/ENCFF274VJU.bed", f"chr1\t100\t221\t{legacy_boundary}\t0.8\n" * 2)
        self.write("tad/ENCFF588KUZ.bed", f"chr1\t110\t211\t{legacy_linear}\t1\n")
        run = self.tadorder()
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual((self.result / "bTADorder").read_text(), f"chr1\t110\t211\t{legacy_boundary}\t0.8|Caki2\n")
        self.assertEqual((self.result / "tTADorder").read_text(), f"chr1\t110\t211\t{legacy_linear}\t1|Caki2\n")


if __name__ == "__main__":
    unittest.main()
