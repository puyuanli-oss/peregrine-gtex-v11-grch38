import csv
from importlib import util
from io import StringIO
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pre-processing"))
from preprocess import gtex_v11

SPEC = util.spec_from_file_location("peregrine_eqtl", ROOT / "code/eQTL/eqtl.py")
eqtl = util.module_from_spec(SPEC)
SPEC.loader.exec_module(eqtl)


class GTExV11Test(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def test_stage_checks_release_and_preserves_native_id(self):
        row = gtex_v11._prepared_row("chrY_120_A_AC_b38", "ENSG1.7_PAR_Y", 1e-9, "Colon_Sigmoid")
        self.assertEqual(row, "chrY\t120\t120\tchrY_120_A_AC_b38\tENSG1.7_PAR_Y_1e-09_Colon_Sigmoid\n")
        with self.assertRaisesRegex(ValueError, "_b38"):
            gtex_v11._prepared_row("1_120_A_C_b37", "ENSG1.7", 1e-9, "Colon_Sigmoid")
        with self.assertRaisesRegex(ValueError, "phenotype ID"):
            gtex_v11._prepared_row("chr1_120_A_C_b38", "chr1:200:300_cluster", 1e-9, "Colon_Sigmoid")
        with self.assertRaisesRegex(ValueError, "p-value"):
            gtex_v11._prepared_row("chr1_120_A_C_b38", "ENSG1.7", float("nan"), "Colon_Sigmoid")

    def test_exclusion_checks_every_exon_chromosome_and_boundary(self):
        source = self.root / ("Colon_Sigmoid" + eqtl.PREPARED_V11_SUFFIX)
        exons = self.root / "exons"
        exons.write_text(
            "chr1\t100\t120\t-\tENSG1.7\tprotein_coding\tKNOWN\t-\n"
            "chr1\t140\t160\t-\tENSG1.7\tprotein_coding\tKNOWN\t-\n"
            "chr1\t121\t140\t-\tENSG2\tprotein_coding\tKNOWN\t-\n"
            "chrY\t7\t11\t-\tENSG1.7_PAR_Y\tprotein_coding\tKNOWN\t-\n"
        )
        source.write_text("".join(
            gtex_v11._prepared_row(variant, gene, 0.1, "Colon_Sigmoid")
            for variant, gene in (
                ("chr1_100_A_G_b38", "ENSG1.7"),
                ("chr1_120_A_G_b38", "ENSG1.7"),
                ("chr1_121_A_G_b38", "ENSG1"),
                ("chr1_140_A_G_b38", "ENSG1.7"),
                ("chr1_160_A_G_b38", "ENSG1.7"),
                ("chr2_121_A_G_b38", "ENSG1"),
                ("chrY_7_A_G_b38", "ENSG1.7_PAR_Y"),
                ("chr1_121_A_G_b38", "ENSG3"),
            )
        ))
        bed, overlaps, unmatched = StringIO(), StringIO(), StringIO()
        counts = eqtl.filter_v11_pairs(
            source, "Colon_Sigmoid", {"ENSG1": "HUMAN|UniProtKB=A"},
            eqtl.closed_exon_index(exons), bed, overlaps, unmatched,
        )
        self.assertEqual(
            counts,
            {"input": 8, "own_exon": 5, "without_panther": 1,
             "without_same_chromosome_annotation": 1, "eligible": 1},
        )
        self.assertEqual(bed.getvalue(), "chr1\t120\t121\tchr1_121_A_G_b38|0.1|HUMAN|UniProtKB=A\n")
        self.assertEqual(len(overlaps.getvalue().splitlines()), 5)
        self.assertIn("chr2_121_A_G_b38", unmatched.getvalue())

    def test_prepared_points_reject_mixed_build_position_or_tissue(self):
        source = self.root / "Lung.bed"
        for row in (
            "chr1\t8\t8\tchr1_8_A_G_b37\tENSG1.1_0.1_Lung\n",
            "chr1\t8\t8\tchr1_7_A_G_b38\tENSG1.1_0.1_Lung\n",
            "chr1\t8\t8\tchr2_8_A_G_b38\tENSG1.1_0.1_Lung\n",
            "chr1\t8\t8\tchr1_8_A_G_b38\tENSG1.1_0.1_Colon_Sigmoid\n",
        ):
            with self.subTest(row=row):
                source.write_text(row)
                with self.assertRaisesRegex(ValueError, "invalid GTEx v11 prepared row"):
                    list(eqtl.prepared_pairs(source, "Lung"))

    def test_rejects_unknown_tissue_before_bedtools(self):
        source = self.root / "prepared"
        source.mkdir()
        (source / ("Kidney_Cortex" + eqtl.PREPARED_V11_SUFFIX)).touch()
        (self.root / "tissuetable_10092018.txt").write_text("31\tLung\n")
        with self.assertRaisesRegex(ValueError, "Missing GTEx v11 tissue code for 'Kidney_Cortex'"):
            eqtl.run_prepared_v11(source, self.root / "out", self.root)
        self.assertFalse((self.root / "out").exists())

    def test_parquet_directory_and_tar_agree(self):
        try:
            import pyarrow as pa
            import pyarrow.parquet as pq
        except ImportError:
            self.skipTest("PyArrow is unavailable")
        source_dir = self.root / "Sourced"
        source_dir.mkdir()
        source = source_dir / ("Colon_Sigmoid" + gtex_v11.PARQUET_SUFFIX)
        pq.write_table(pa.table({
            "phenotype_id": ["ENSG1.2"], "variant_id": ["chr1_250_A_C_b38"], "pval_nominal": [0.1]
        }), source)
        archive = self.root / "GTEx_Analysis_v11_eQTL.tar"
        with tarfile.open(archive, "w") as out:
            out.add(source, arcname="./GTEx_Analysis_v11_eQTL/" + source.name)
        output_from_directory, output_from_tar = self.root / "direct", self.root / "archive"
        self.assertEqual(gtex_v11.prepare_gtex_v11(source_dir, output_from_directory), {"Colon_Sigmoid": 1})
        self.assertEqual(gtex_v11.prepare_gtex_v11(archive, output_from_tar), {"Colon_Sigmoid": 1})
        name = "Colon_Sigmoid" + eqtl.PREPARED_V11_SUFFIX
        self.assertEqual((output_from_directory / name).read_bytes(), (output_from_tar / name).read_bytes())
        self.assertEqual((output_from_tar / name).read_text(), "chr1\t250\t250\tchr1_250_A_C_b38\tENSG1.2_0.1_Colon_Sigmoid\n")

    def test_duplicate_tar_tissue_is_not_silently_replaced(self):
        source = self.root / ("Lung" + gtex_v11.PARQUET_SUFFIX)
        source.write_bytes(b"Parquet bytes do not need to be read for this inventory check")
        archive = self.root / "source.tar"
        with tarfile.open(archive, "w") as out:
            out.add(source, arcname="A/" + source.name)
            out.add(source, arcname="B/" + source.name)
        with self.assertRaisesRegex(ValueError, "multiple GTEx v11.*Lung"):
            gtex_v11.prepare_gtex_v11(archive, self.root / "outputs")
        self.assertFalse((self.root / "outputs").exists())

    @unittest.skipUnless(shutil.which("bedtools"), "BEDTools is unavailable")
    def test_cli_reports_links_and_summary_using_true_bed_edges(self):
        source = self.root / "prep"
        source.mkdir()
        (self.root / "eQTL").mkdir()
        (self.root / "eQTL/exons_genes.txt").write_text("chr1\t10\t15\t-\tENSG1\tprotein_coding\tKNOWN\t-\n")
        panther_id = "HUMAN|UniProtKB=A"
        (self.root / "pantherGeneList.txt").write_text(f"{panther_id}\tENSG1\n")
        (self.root / "tissuetable_10092018.txt").write_text("23\tColon Sigmoid\n")
        (self.root / "CREbedDBenhancers_10092018").write_text("chr1\t15\t17\tE1\nchr1\t17\t18\tE2\n")
        (source / ("Colon_Sigmoid" + eqtl.PREPARED_V11_SUFFIX)).write_text("".join(
            gtex_v11._prepared_row(variant, "ENSG1.2", 0.1, "Colon_Sigmoid")
            for variant in (
                "chr1_15_A_C_b38", "chr1_16_A_C_b38", "chr1_16_A_C_b38",
                "chr1_17_A_C_b38", "chr1_18_A_C_b38", "chr1_19_A_C_b38",
            )
        ))
        output = self.root / "out"
        result = subprocess.run(
            [sys.executable, ROOT / "code/eQTL/eqtl.py", output, "--prepared-v11", source],
            cwd=self.root, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((output / "linksDBeqtl").read_text().splitlines(), [
            f"E1\t{panther_id}\tchr1_16_A_C_b38\t0.1\t23\t2",
            f"E1\t{panther_id}\tchr1_17_A_C_b38\t0.1\t23\t2",
            f"E2\t{panther_id}\tchr1_18_A_C_b38\t0.1\t23\t2",
        ])
        self.assertEqual((output / "linksDBnumeqtl").read_text(),
                         eqtl.SUMMARY_HEADER + f"E1\t{panther_id}\t23\t2\t2\nE2\t{panther_id}\t23\t1\t2\n")
        with (output / "eqtl_v11_audit.tsv").open() as audit:
            counts = next(csv.DictReader(audit, delimiter="\t"))
        self.assertEqual([counts[name] for name in ("input", "own_exon", "enhancer_intersections", "links")],
                         ["6", "1", "4", "3"])
