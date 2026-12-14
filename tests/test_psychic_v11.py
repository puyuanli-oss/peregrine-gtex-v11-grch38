import importlib.util
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch


PROJECT = Path(__file__).resolve().parents[1]
SOURCE = PROJECT / 'code' / 'heirarchicalTAD' / 'heirarchicalTAD.py'
SPEC = importlib.util.spec_from_file_location('peregrine_psychic', SOURCE)
psychic = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(psychic)


class PsychicV11Tests(unittest.TestCase):
    def test_manifest_requires_unique_sample_ids_and_mapped_tissues(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            (root / 'legacy-name.bed').touch()
            manifest = root / 'samples.tsv'
            manifest.write_text('sample_id\ttissue\tpath\nrow1\tIMR90\tlegacy-name.bed\n')
            self.assertEqual(
                psychic.load_samples(manifest, {'IMR90': '54'}),
                {'row1': ('IMR90', root / 'legacy-name.bed')},
            )
            with self.assertRaisesRegex(ValueError, 'no tissue code'):
                psychic.load_samples(manifest, {'hES': '50'})
            with manifest.open('a') as out:
                out.write('row1\tIMR90\tlegacy-name.bed\n')
            with self.assertRaisesRegex(ValueError, 'duplicate sample ID'):
                psychic.load_samples(manifest, {'IMR90': '54'})

    def test_hgnc_formats_prioritize_approved_id_and_reject_ambiguous_fallback(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            current = root / 'hgnc-current.tsv'
            current.write_text(
                'hgnc_id\tsymbol\tstatus\tuniprot_ids\tensembl_gene_id\n'
                'HGNC:1\tGENE1\tApproved\tP2\tENSG000001.3\n'
                'HGNC:7\tAMBIG\tApproved\tP1|P2\tENSG000001.3\n'
                'HGNC:9\tOLD\tEntry Withdrawn\tP2\tENSG000002.3\n'
            )
            legacy = root / 'hgnc-legacy.tsv'
            legacy.write_text(
                'HGNC ID\tStatus\tApproved symbol\tApproved name\tUniProt accession\tEnsembl gene ID\n'
                'HGNC:8\tApproved\tENSEMBL_ONLY\tTest gene\t\tENSG000002.3\n'
            )
            panther = root / 'pantherGeneList.txt'
            first = 'HUMAN|HGNC=1|UniProtKB=P1'
            second = 'HUMAN|HGNC=2|UniProtKB=P2'
            panther.write_text(f'{first}\tENSG000001\n{second}\tENSG000002.1\n')
            records = list(psychic.hgnc_records(current)) + list(psychic.hgnc_records(legacy))
            known, resolved = psychic.approve_symbol_links(
                records, psychic.v11_panther_lookup(panther), root / 'normalized.tsv',
            )
            self.assertEqual(known, {'GENE1', 'AMBIG', 'ENSEMBL_ONLY'})
            self.assertEqual(resolved, {'GENE1': first, 'ENSEMBL_ONLY': second})

    def test_uniprot_fallback_drops_conflicting_accession_records(self):
        with TemporaryDirectory() as temp:
            source = Path(temp) / 'mapping.tsv'
            source.write_text(
                'P1\tGene_Name\tGOOD\nP1\tHGNC\tHGNC:1\nP1\tEnsembl\tENSG000001.2\n'
                'P2\tGene_Name\tA\nP2\tGene_Name\tB\nP2\tHGNC\tHGNC:2\n'
                'P3\tRefSeq\tIGNORED\n'
            )
            self.assertEqual(list(psychic.uniprot_records(source)), [('HGNC:1', 'GOOD', 'P1', 'ENSG000001')])

    def test_explicit_samples_keep_real_tissue_and_psychic_pvalue_field(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            data = root / 'input-name-does-not-identify-tissue.bed'
            data.write_text('chr1\t-10\t0\tREMOVED:0:0\nchr1\t100\t200\tGENE1:-20Kb:1e-5:4e-9\n')
            manifest = root / 'samples.tsv'
            manifest.write_text(
                'sample_id\ttissue\tpath\n'
                f'row1\tIMR90\t{data.name}\nrow2\thES\t{data.name}\n'
            )
            panther_id = 'HUMAN|HGNC=1|UniProtKB=P1'
            (root / 'pantherGeneList.txt').write_text(f'{panther_id}\tENSG000001\n')
            direct = root / 'hgnc.tsv'
            direct.write_text('hgnc_id\tsymbol\tuniprot_ids\tensembl_gene_id\nHGNC:1\tGENE1\t\t\n')
            output = root / 'output'
            output.mkdir()

            def record_overlap(enhancer_path, predictions, intersection):
                self.assertEqual(enhancer_path, 'CREbedDBenhancers_10092018')
                self.assertEqual(predictions.read_text(), 'chr1\t100\t200\tGENE1:-20Kb:1e-5:4e-9\n')
                intersection.write_text('chr1\t110\t190\tE1\t' + predictions.read_text())

            previous = Path.cwd()
            try:
                os.chdir(root)
                with patch.object(psychic, 'bedtoolIntersect', side_effect=record_overlap):
                    psychic.run_samples(output, manifest, direct, {'IMR90': '54', 'hES': '50'})
            finally:
                os.chdir(previous)
            self.assertEqual(
                (output / 'PSYCHIClinksDB').read_text(),
                f'E1\t{panther_id}\t54\t1e-5\t4\nE1\t{panther_id}\t50\t1e-5\t4\n',
            )


if __name__ == '__main__':
    unittest.main()
