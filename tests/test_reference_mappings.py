import gzip
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from test_v11_pipeline import runner

references = runner.reference_mappings
FIRST = "HUMAN|HGNC=1|UniProtKB=P00001"
SECOND = "HUMAN|Ensembl=ENSG00000000002.3|UniProtKB=P00002"


class ReferenceMappingsTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)

    def stage_panther(self, rows):
        source = self.root / "panther.tsv.gz"
        with gzip.open(source, "wt", encoding="utf-8") as handle:
            handle.write(rows)
        self.canonical = self.root / "canonical.tsv"
        self.candidates = self.root / "candidates.tsv"
        self.report = self.root / "ambiguous.tsv"
        return references.stage_panther(source, self.canonical, self.candidates, self.report)

    def test_split_and_deduplicate_without_selecting_ambiguous_genes(self):
        stats, ensembl, hgnc = self.stage_panther(
            f"{FIRST}\tENSG00000000001.1, ENSG00000000003\n"
            f"{FIRST}\tENSG00000000001\n"
            f"{SECOND}\tENSG00000000002,ENSG00000000003\n"
        )
        self.assertEqual(stats["canonical_ensg"], 2)
        self.assertEqual(stats["ambiguous_ensg"], 1)
        self.assertEqual(stats["expanded_pairs"], 4)
        self.assertEqual(self.canonical.read_text(), (
            f"{FIRST}\tENSG00000000001\n{SECOND}\tENSG00000000002\n"
        ))
        self.assertIn(f"{FIRST}\tENSG00000000003", self.candidates.read_text())
        self.assertIn(f"{SECOND}\tENSG00000000003", self.candidates.read_text())
        self.assertEqual(len(self.report.read_text().splitlines()), 3)
        self.assertIn(("P00002", "ENSG00000000003"), ensembl)
        self.assertEqual(hgnc, {("P00001", "HGNC:1")})

    def test_uniprot_checks_all_support_and_rejects_nonhuman_taxonomy(self):
        _, ensembl, hgnc = self.stage_panther(f"{FIRST}\tENSG00000000001\n")
        source = self.root / "idmapping.gz"
        destination = self.root / "idmapping"
        text = ("P00001\tNCBI_TaxID\t9606\nP00001\tHGNC\tHGNC:1\n"
                "P00001\tGene_Name\tGENE1\nP00001\tEnsembl\tENSG00000000001.19\n")
        with gzip.open(source, "wt", encoding="utf-8") as handle:
            handle.write(text)
        report = references.stage_uniprot(source, destination, ensembl, hgnc, require_agreement=True)
        self.assertEqual(report["panther_accession_ensg_pairs_supported"], 1)
        self.assertEqual(report["panther_accession_hgnc_pairs_supported"], 1)
        self.assertEqual(destination.read_text(), text)
        with gzip.open(source, "wt", encoding="utf-8") as handle:
            handle.write(text.replace("9606", "10090"))
        with self.assertRaisesRegex(ValueError, "human taxonomy ID"):
            references.stage_uniprot(source, destination, ensembl, hgnc, require_agreement=True)
        with gzip.open(source, "wt", encoding="utf-8") as handle:
            handle.write(text.replace("HGNC:1", "HGNC:2"))
        with self.assertRaisesRegex(ValueError, "consistency check failed"):
            references.stage_uniprot(source, destination, ensembl, hgnc, require_agreement=True)

    def test_bundled_checksum_detects_changes(self):
        source = self.root / "panther.tsv.gz"
        source.write_bytes(b"changed")
        with patch.dict(references.BUNDLED_CHECKSUMS, {source: "0" * 64}):
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                references.verify_bundled(source)
