import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pre-processing"))
from preprocess.annotations_v11 import GRCH38_SIZES, prepare_annotations_v11


def gtf_row(chrom, feature, start, end, strand, gene, transcript=None, tags=()):
    attrs = [f'gene_id "{gene}";', 'gene_type "protein_coding";']
    if transcript:
        attrs.append(f'transcript_id "{transcript}";')
    attrs.extend(f'tag "{tag}";' for tag in tags)
    return f'{chrom}\tHAVANA\t{feature}\t{start}\t{end}\t.\t{strand}\t.\t{" ".join(attrs)}\n'


class TestV11Annotations(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.gtf = self.root / "gencode.gtf.gz"
        self.panther = self.root / "pantherGeneList.txt"
        genes = ("ENSG000001", "ENSG000002", "ENSG000003", "ENSG000004", "ENSG000007", "ENSG000001_PAR_Y")
        self.panther.write_text("".join(f"HUMAN|HGNC={index}|UniProtKB=Q{index}\t{gene}\n"
                                        for index, gene in enumerate(genes, 1)))
        self.promoters = self.root / "prepared" / "promoters.bed"
        self.exons = self.root / "prepared" / "exons.tsv"

    def write_gtf(self, features, header="##description: human genome (GRCh38), version 47\n"):
        with gzip.open(self.gtf, "wt") as gtffile:
            gtffile.write(header)
            gtffile.writelines(features)

    def prepare(self):
        return prepare_annotations_v11(self.gtf, self.panther, self.exons, self.promoters)

    def test_shared_promoter_and_exon_coordinate_contract(self):
        chr2_end = GRCH38_SIZES["chr2"]
        features = [
            gtf_row("chr1", "gene", 855, 3000, "+", "ENSG000001.7"),
            gtf_row("chr1", "transcript", 855, 3000, "+", "ENSG000001.7", "ENST000001.1"),
            gtf_row("chr1", "transcript", 1000, 3000, "+", "ENSG000001.7", "ENST000002.1", ("Ensembl_canonical",)),
            gtf_row("chr1", "transcript", 1100, 3000, "+", "ENSG000001.7", "ENST000003.1", ("MANE_Select",)),
            gtf_row("chr1", "exon", 1100, 1150, "+", "ENSG000001.7", "ENST000003.1"),
            gtf_row("chr1", "exon", 855, 920, "+", "ENSG000001.7", "ENST000001.1"),
            gtf_row("2", "gene", chr2_end - 1000, chr2_end - 50, "-", "ENSG000002.9"),
            gtf_row("2", "transcript", chr2_end - 1000, chr2_end - 200, "-", "ENSG000002.9", "ENST000004.1", ("Ensembl_canonical",)),
            gtf_row("2", "transcript", chr2_end - 1000, chr2_end - 50, "-", "ENSG000002.9", "ENST000005.1"),
            gtf_row("chr3", "gene", 1, 3000, "+", "ENSG000003.2"),
            gtf_row("chr3", "transcript", 200, 3000, "+", "ENSG000003.2", "ENST000006.1"),
            gtf_row("chr3", "transcript", 400, 3000, "+", "ENSG000003.2", "ENST000007.1"),
            gtf_row("chr3", "gene", 1, 600, "+", "ENSG000004.1"),
            gtf_row("chr3", "gene", 2000, 3000, "-", "ENSG000007.4"),
            gtf_row("chrX", "gene", 1100, 4800, "+", "ENSG000005.1"),
            gtf_row("chrY", "gene", 1170, 4810, "+", "ENSG000001.7_PAR_Y"),
            gtf_row("chrY", "exon", 1170, 1230, "+", "ENSG000001.7_PAR_Y"),
            gtf_row("chrM", "exon", 500, 600, "+", "ENSG000006.1"),
        ]
        self.write_gtf(features)
        audit = self.prepare()
        self.assertEqual(
            self.promoters.read_text().splitlines(),
            [
                "chr1\t499\t1099\tENSG000001",
                f"chr2\t{chr2_end - 200}\t{chr2_end}\tENSG000002",
                "chr3\t0\t199\tENSG000003",
                "chr3\t3000\t3600\tENSG000007",
                "chrY\t569\t1169\tENSG000001_PAR_Y",
            ],
        )
        self.assertEqual(
            self.exons.read_text().splitlines(),
            [
                "chr1\t1100\t1150\t-\tENSG000001\tprotein_coding\tKNOWN\tLCIZ",
                "chr1\t855\t920\t-\tENSG000001\tprotein_coding\tKNOWN\tLCIZ",
                "chrY\t1170\t1230\t-\tENSG000001_PAR_Y\tprotein_coding\tKNOWN\tLCIZ",
            ],
        )
        self.assertEqual(audit["excluded_noncanonical_feature_rows"], 1)
        self.assertEqual(audit["clipped_promoters"], 2)
        self.assertEqual(audit["zero_width_promoters"], 1)
        self.assertEqual(audit["promoter_tss_sources"],
                         {"MANE_Select": 1, "Ensembl_canonical": 1, "upstream_transcript": 1, "gene_feature": 2})
        forward = self.promoters.read_bytes()
        self.write_gtf(reversed(features))
        self.prepare()
        self.assertEqual(self.promoters.read_bytes(), forward)

    def test_reject_missing_wrong_or_ambiguous_build_before_publishing(self):
        features = [
            gtf_row("chr1", "gene", 1000, 3000, "+", "ENSG000001.7"),
            gtf_row("chr1", "exon", 1000, 1150, "+", "ENSG000001.7"),
        ]
        self.write_gtf(features)
        self.prepare()
        prior_promoters, prior_exons = self.promoters.read_bytes(), self.exons.read_bytes()
        for header in ("##genome-build GRCh37.p13\n",
                       "##description: GRCh38 annotation mapped to GRCh37\n",
                       "##provider: GENCODE\n"):
            with self.subTest(header=header):
                self.write_gtf(features, header)
                with self.assertRaisesRegex(ValueError, "expected a GRCh38 GTF header"):
                    self.prepare()
                self.assertEqual(self.promoters.read_bytes(), prior_promoters)
                self.assertEqual(self.exons.read_bytes(), prior_exons)

    def test_chia_can_preflight_the_shared_bed_and_v7_gene_table(self):
        (self.root / "tissuetable_10092018.txt").write_text("55\tK562\n")
        (self.root / "CREbedDBenhancers_10092018").write_text("chr1\t2000\t2100\tE1\n")
        manifest = self.root / "samples.tsv"
        manifest.write_text("sample_id\tcell_type\ttarget_protein\tmango_file\ns1\tK562\tPOLR2A\ts1.mango\n")
        (self.root / "s1.mango").write_text("chr1\t401\t1000\tchr1\t2000\t2100\t4\t0.001\n")
        self.write_gtf([
            gtf_row("chr1", "gene", 1000, 3000, "+", "ENSG000001.7"),
            gtf_row("chr1", "exon", 1000, 1150, "+", "ENSG000001.7"),
        ])
        self.prepare()
        command = [sys.executable, str(ROOT / "code/chia_pet/ChIA_PET.py"), str(self.root / "links"),
                   "--repo-root", str(self.root), "--manifest", str(manifest), "--check-inputs"]
        process = subprocess.run([*command, "--promoters", str(self.promoters)], capture_output=True, text=True)
        self.assertEqual(process.returncode, 0, process.stderr)
        self.assertIn("ChIA-PET inputs OK", process.stdout)

        legacy = self.root / "genes.txt"
        legacy.write_text("ENSG000001\t1000\t3000\t1000\t1\t1\n")
        process = subprocess.run([*command, "--genes", str(legacy)], capture_output=True, text=True)
        self.assertEqual(process.returncode, 0, process.stderr)

        self.promoters.write_text("chr1\t1000\t1100\tENSG000008\n")
        process = subprocess.run([*command, "--promoters", str(self.promoters)], capture_output=True, text=True)
        self.assertEqual(process.returncode, 1)
        self.assertIn("PANTHER-mapped promoter", process.stderr)


if __name__ == "__main__":
    unittest.main()
