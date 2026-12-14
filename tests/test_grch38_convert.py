"""Conversion and schema checks with deterministic synthetic UCSC chain data."""

import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pre-processing"))

from preprocess.grch38_convert import ChainLiftOver, LiftedInterval, UnmappedInterval, stage_intervals


CHAIN = """chain 100 chr1 249250621 + 100 500 chr1 248956422 + 1100 1500 1
400

chain 50 chr1 249250621 + 410 450 chr4 190214555 + 100 140 2
40

chain 50 chr1 249250621 + 800 900 chr4 190214555 + 700 800 3
100

chain 90 chr2 243199373 + 100 300 chr2 242193529 - 200 400 4
200

chain 90 chr3 198022430 + 100 200 chr3 198295559 + 1000 1098 5
40 4 2
56
"""


class CoordinateConversionTests(unittest.TestCase):
    def setUp(self):
        working = tempfile.TemporaryDirectory()
        self.addCleanup(working.cleanup)
        self.root = Path(working.name)
        chain = self.root / "forward.chain.gz"
        with gzip.open(chain, "wt", encoding="utf-8") as handle:
            handle.write(CHAIN)
        self.lifter = ChainLiftOver(chain)
        self.lifter.validate_human_builds()

    def stage(self, kind, content, assembly="GRCh37", **options):
        source = self.root / f"{kind}.source.gz"
        destination = self.root / f"{kind}.bed"
        rejects = self.root / f"{kind}.rejects.tsv"
        with gzip.open(source, "wt", encoding="utf-8") as handle:
            handle.write(content)
        counts = stage_intervals(
            source, destination, kind, assembly,
            lifter=self.lifter, rejected=rejects, **options,
        )
        return destination.read_text(), rejects.read_text(), counts

    def test_liftover_aligns_ends_through_gaps_and_rejects_distinct_targets(self):
        self.assertEqual(self.lifter.lift("chr3", 100, 200), LiftedInterval("chr3", 1000, 1098))
        for interval in ((130, 142), (142, 170), (130, 165)):
            with self.subTest(interval=interval), self.assertRaisesRegex(UnmappedInterval, "unmapped"):
                self.lifter.lift("chr3", *interval)
        with self.assertRaisesRegex(UnmappedInterval, "ambiguous"):
            self.lifter.lift("1", 430, 435)

    def test_rejects_reversed_or_malformed_chain_headers(self):
        broken = self.root / "broken.chain"
        broken.write_text(CHAIN.replace("400\n\n", "390\n\n", 1))
        with self.assertRaisesRegex(ValueError, "endpoint"):
            ChainLiftOver(broken)
        broken.write_text(CHAIN.replace("249250621", "248956422").replace("248956422 + 1100", "249250621 + 1100"))
        with self.assertRaisesRegex(ValueError, "GRCh37-to-GRCh38"):
            ChainLiftOver(broken).validate_human_builds()

    def test_enhancer_id_and_psychic_payload_survive_and_rejections_are_counted(self):
        output, rejected, counts = self.stage(
            "enhancer", "track name=test\n1\t110\t120\tEH37E1\nchr1\t430\t435\tEH37E2\n",
        )
        self.assertEqual(output, "chr1\t1110\t1120\tEH37E1\n")
        self.assertIn("3\tambiguous_mapping\tchr1", rejected)
        self.assertEqual(counts, {"kept": 1, "rejected": 1, "skipped": 1, "ambiguous_mapping": 1})
        output, rejected, counts = self.stage(
            "psychic", "chr1\t-1\t40\tfoo\nchr1\t111\t122\tGENE:-2kb:0:4e-4:ABC\n",
        )
        self.assertEqual(output, "chr1\t1111\t1122\tGENE:-2kb:0:4e-4:ABC\n")
        self.assertIn("1\tnegative_coordinate\t", rejected)
        self.assertEqual(counts["kept"], 1)

    def test_boundary_tad_rewrites_both_names_and_reorders_reverse_map(self):
        output, rejected, counts = self.stage(
            "btad",
            "chr1\t110\t280\tA|hg19|chr1:110-120___B|hg19|chr1:270-280\t0.8\n"
            "chr2\t110\t190\tC|hg19|chr2:110-130___D|GRCh37|chr2:170-190\t0.2\n"
            "chr1\t110\t850\tE|hg19|chr1:110-120___F|hg19|chr1:840-850\t0.1\n",
        )
        self.assertEqual(
            output,
            "chr1\t1110\t1280\tA|hg38|chr1:1110-1120___B|hg38|chr1:1270-1280\t0.8\n"
            "chr2\t242193239\t242193319\tD|hg38|chr2:242193239-242193259___"
            "C|hg38|chr2:242193299-242193319\t0.2\n",
        )
        self.assertIn("incoherent_mapped_boundaries", rejected)
        self.assertEqual(counts["rejected"], 1)

    def test_linear_tad_validates_outer_and_tag_coordinates(self):
        output, rejected, counts = self.stage(
            "ttad",
            "chr1\t100\t280\tDomain|hg19|chr1:101-280\t1000\n"
            "chr1\t130\t250\tWrong|hg19|chr1:132-250\t1000\n",
            embedded_coordinates="one-based-closed",
        )
        self.assertEqual(output, "chr1\t1100\t1280\tDomain|hg38|chr1:1100-1280\t1000\n")
        self.assertIn("inconsistent_tad_interval", rejected)
        self.assertEqual(counts["rejected"], 1)

    def test_interaction_requires_both_anchors_and_preserves_pair_metadata(self):
        output, rejected, counts = self.stage(
            "mango",
            "chr1\t100\t101\tchr1\t270\t280\t12\t1e-7\n"
            "chr1\t100\t101\tchr1\t700\t710\t9\t2e-7\n",
        )
        self.assertEqual(output, "chr1\t1100\t1101\tchr1\t1270\t1280\t12\t1e-7\n")
        self.assertIn("unmapped_interval", rejected)
        self.assertEqual(counts["rejected"], 1)

    def test_grch38_native_checks_bounds_and_converts_one_based_single_base(self):
        output, rejected, counts = self.stage(
            "enhancer",
            "chr1\t1\t1\tfirst\nchr1\t248956422\t248956422\tlast\nchr1\t248956423\t248956423\texcess\n",
            assembly="GRCh38", coordinates="one-based-closed",
        )
        self.assertEqual(output, "chr1\t0\t1\tfirst\nchr1\t248956421\t248956422\tlast\n")
        self.assertIn("coordinate_exceeds_chromosome_length", rejected)
        self.assertEqual(counts["kept"], 2)

    def test_metadata_with_contradictory_build_is_rejected(self):
        output, rejected, counts = self.stage(
            "btad", "chr1\t10\t280\tA|hg19|chr1:10-120___B|hg38|chr1:270-280\t0.8\n",
            assembly="GRCh38",
        )
        self.assertEqual(output, "")
        self.assertIn("tad_assembly_mismatch", rejected)
        self.assertEqual(counts["rejected"], 1)

    def test_shared_source_locus_stays_coherent_across_assays(self):
        enhancer, _, _ = self.stage("enhancer", "chr1\t110\t125\tE1\n")
        psychic, _, _ = self.stage("psychic", "chr1\t105\t140\tGENE:payload\n")
        btad, _, _ = self.stage(
            "btad", "chr1\t100\t150\tA|hg19|chr1:100-104___B|hg19|chr1:144-150\t0.8\n",
        )
        ttad, _, _ = self.stage("ttad", "chr1\t100\t150\tTAD|hg19|chr1:100-150\t1000\n")
        mango, _, _ = self.stage("mango", "chr1\t110\t125\tchr1\t140\t145\t8\t2e-7\n")
        chrom, start, end, _ = enhancer.strip().split("\t")
        for record in (psychic, btad, ttad):
            assay_chrom, assay_start, assay_end = record.strip().split("\t")[:3]
            self.assertEqual(assay_chrom, chrom)
            self.assertLessEqual(int(assay_start), int(start))
            self.assertGreaterEqual(int(assay_end), int(end))
        self.assertEqual(mango.strip().split("\t")[:3], [chrom, start, end])

    def test_validates_coordinates_field_and_output_paths(self):
        path = self.root / "original.bed"
        path.write_text("chr1\t10\t20\tID\n")
        with self.assertRaisesRegex(ValueError, "paths must be distinct"):
            stage_intervals(path, path, "enhancer", "GRCh38")
        with self.assertRaisesRegex(ValueError, "one-based-closed"):
            stage_intervals(path, self.root / "out", "enhancer", "GRCh38", coordinates="gff-like")
        self.assertEqual(path.read_text(), "chr1\t10\t20\tID\n")


if __name__ == "__main__":
    unittest.main()
