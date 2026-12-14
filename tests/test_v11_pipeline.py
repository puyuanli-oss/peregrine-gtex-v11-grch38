import importlib.util
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import run_peregrine_v11 as runner


def write_fixture(root):
    def write(name, contents):
        (root / name).write_text(contents, encoding="utf-8")
        return name

    attributes = 'gene_id "ENSG00000000001.2"; gene_type "protein_coding";'
    write("genes.gtf", "##genome-build GRCh38\n"
          f"chr1\tGENCODE\tgene\t2001\t2300\t.\t+\t.\t{attributes}\n"
          f'chr1\tGENCODE\ttranscript\t2001\t2300\t.\t+\t.\t{attributes} transcript_id "ENST00000000001.1"; tag "MANE_Select";\n'
          f"chr1\tGENCODE\texon\t2001\t2050\t.\t+\t.\t{attributes}\n")
    write("chain.txt", "chain 1000 chr1 249250621 + 0 10000 chr1 248956422 + 1000 11000 1\n10000\n")
    write("panther.tsv", "HUMAN|HGNC=1|UniProtKB=P00001\tENSG00000000001\n")
    write("tissues.tsv", "31\tLung\n50\thES\n55\tK562\n65\tCaki2\n")
    write("hgnc.tsv",
          "HGNC ID\tStatus\tApproved symbol\tApproved name\tUniProt accession\tEnsembl gene ID\n"
          "HGNC:1\tApproved\tGENE1\tGene 1\tP00001\tENSG00000000001\n")
    write("enhancers.bed", "chr1\t2000\t2100\tE1\nchr1\t1010\t1040\tE-exon\n")
    write("psychic.bed", "chr1\t1990\t2110\tGENE1:-1Kb:1e-6:1e-7:1:2\n")
    write("mango.tsv", "chr1\t450\t900\tchr1\t1990\t2110\t20\t1e-6\n")
    write("btad.bed", "chr1\t0\t3600\tbound1|hg19|chr1:0-100___bound2|hg19|chr1:3500-3600\t0.8\n")
    write("ttad.bed", "chr1\t0\t3600\ttad1|hg19|chr1:0-3600\t1000\n")
    (root / "gtex").mkdir()
    manifest = {
        "gtf": "genes.gtf", "gtex": "gtex", "panther": "panther.tsv", "tissues": "tissues.tsv",
        "hgnc": "hgnc.tsv", "chain": "chain.txt",
        "enhancers": {"path": "enhancers.bed", "assembly": "GRCh37"},
        "psychic": [{"sample_id": "hES_original", "tissue": "hES", "path": "psychic.bed",
                     "species": "human", "assembly": "GRCh37"}],
        "btad": [{"sample_id": "b1", "tissue": "Caki2", "path": "btad.bed", "assembly": "GRCh37"}],
        "ttad": [{"sample_id": "t1", "tissue": "Caki2", "path": "ttad.bed", "assembly": "GRCh37"}],
        "chia": [{"sample_id": "K562_polr2a", "cell_type": "K562", "target_protein": "POLR2A",
                  "path": "mango.tsv", "assembly": "GRCh37"}],
    }
    write("manifest.json", json.dumps(manifest))
    return root / "manifest.json"


def stage_fixture_pairs(source, destination):
    (destination / "Lung.signif_variant_gene_pairs.bed").write_text(
        "chr1\t3051\t3051\tchr1_3051_A_G_b38\tENSG00000000001.2_0.001_Lung\n"
        "chr1\t2030\t2030\tchr1_2030_A_G_b38\tENSG00000000001.2_0.002_Lung\n",
        encoding="utf-8",
    )
    return {"Lung": 2}


def assert_links(test, results):
    gene = "HUMAN|HGNC=1|UniProtKB=P00001"
    expected = {
        "eQTL/linksDBeqtl": f"E1\t{gene}\tchr1_3051_A_G_b38\t0.001\t31\t2\n",
        "heirarchicalTAD/PSYCHIClinksDB": f"E1\t{gene}\t50\t1e-6\t4\n",
        "chia_pet/linksDBchia": f"E1\t{gene}\t55\t1\n",
        "tad/linksDBtad": f"E1\t{gene}\t65\t3\n",
    }
    for name, expected_content in expected.items():
        test.assertEqual((results / name).read_text(), expected_content, name)


class PipelineTests(unittest.TestCase):
    def test_postrun_rows_use_shared_reference_ids(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest = write_fixture(root)
            run = root / "run"
            with patch.object(runner.gtex_v11, "prepare_gtex_v11", stage_fixture_pairs):
                runner.prepare(manifest, run)
            output = root / "results"
            for filename in (
                "eQTL/linksDBeqtl", "eQTL/linksDBnumeqtl", "heirarchicalTAD/PSYCHIClinksDB",
                "chia_pet/linksDBchia", "tad/linksDBtad",
            ):
                path = output / filename
                path.parent.mkdir(exist_ok=True, parents=True)
                path.touch()
            summary = output / "eQTL/linksDBnumeqtl"
            summary.write_text("enhancer\tgene\ttissue\tnumber_of_eQTL\tassay\n")
            tad = output / "tad/linksDBtad"
            tad.write_text("E1\tHUMAN|HGNC=1|UniProtKB=P00001\t65\t3\n")
            self.assertEqual(runner.validate_links(run / "prepared", output)["tad/linksDBtad"], 1)
            tad.write_text("UNKNOWN\tHUMAN|HGNC=1|UniProtKB=P00001\t65\t3\n")
            with self.assertRaisesRegex(ValueError, "unknown enhancer"):
                runner.validate_links(run / "prepared", output)

    def test_stages_same_locus_and_detects_untracked_changes(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest = write_fixture(root)
            run = root / "run"
            with patch.object(runner.gtex_v11, "prepare_gtex_v11", stage_fixture_pairs):
                runner.prepare(manifest, run)
            report = runner.check(run)
            prepared = run / "prepared"
            self.assertEqual(report["gtex_pairs_per_tissue"], {"Lung": 2})
            self.assertEqual(report["tracks"]["enhancers"]["counts"]["kept"], 2)
            self.assertEqual((prepared / "CREbedDBenhancers_10092018").read_text(),
                             "chr1\t3000\t3100\tE1\nchr1\t2010\t2040\tE-exon\n")
            self.assertEqual((prepared / "tad/TSSgenesbed").read_text(),
                             "chr1\t1400\t2000\tENSG00000000001\n")
            self.assertIn("chr1:4500-4600", (prepared / "tad/domains/btad-b1.bed").read_text())
            self.assertEqual((prepared / "heirarchicalTAD/data/hES_original.bed").read_text().split("\t")[:3],
                             ["chr1", "2990", "3110"])
            self.assertEqual((prepared / "chia_pet/mango/K562_polr2a.mango").read_text().split("\t")[:6],
                             ["chr1", "1450", "1900", "chr1", "2990", "3110"])
            self.assertEqual((root / "enhancers.bed").read_text().split("\t")[:3], ["chr1", "2000", "2100"])
            with (prepared / "CREbedDBenhancers_10092018").open("a") as changed:
                changed.write("chr1\t1\t2\tstray\n")
            with self.assertRaisesRegex(ValueError, "changed after validation"):
                runner.check(run)

    def test_rejects_mouse_and_missing_chain(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            path = write_fixture(root)
            manifest = json.loads(path.read_text())
            run = root / "run"
            manifest["psychic"][0]["species"] = "mouse"
            path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "explicitly declare species human"):
                runner.prepare(path, run)
            manifest["psychic"][0]["species"] = "human"
            del manifest["chain"]
            path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "require the human hg19-to-hg38 chain"):
                runner.prepare(path, run)
            self.assertFalse(run.exists())

    @unittest.skipUnless(
        shutil.which("bedtools") and all(importlib.util.find_spec(package) for package in (
            "pyarrow", "pandas", "numpy", "pybedtools", "pysam",
        )),
        "requires real BEDTools and the full Python dependencies",
    )
    def test_full_workflow_remaps_all_assays_and_retains_supported_links(self):
        import pyarrow as pa
        import pyarrow.parquet as pq

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest = write_fixture(root)
            pq.write_table(pa.table({
                "variant_id": ["chr1_3051_A_G_b38", "chr1_2030_A_G_b38"],
                "phenotype_id": ["ENSG00000000001.2"] * 2,
                "pval_nominal": [0.001, 0.002],
            }), root / "gtex/Lung.v11.eQTLs.signif_pairs.parquet")
            run = root / "run"
            self.assertEqual(runner.main(["all", str(manifest), str(run)]), 0)
            assert_links(self, run / "results")


if __name__ == "__main__":
    unittest.main()
