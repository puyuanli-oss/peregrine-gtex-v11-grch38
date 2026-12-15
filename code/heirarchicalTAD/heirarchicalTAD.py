from collections import defaultdict
import csv
import os
from pathlib import Path
import re
import shutil
import glob
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('target_path')
parser.add_argument('--samples', type=Path, help='TSV with sample_id, tissue and path columns')
parser.add_argument('--hgnc', type=Path, help='Approved HGNC TSV for an explicit sample run')

SAMPLE_FIELDS = ('sample_id', 'tissue', 'path')
HGNC_FIELDS = (
    ('HGNC ID', 'Approved symbol', 'UniProt accession', 'Ensembl gene ID'),
    ('hgnc_id', 'symbol', 'uniprot_ids', 'ensembl_gene_id'),
)


def load_samples(manifest, tissues):
    samples = {}
    with manifest.open(encoding='utf-8', newline='') as src:
        reader = csv.DictReader(src, delimiter='\t')
        if tuple(reader.fieldnames or ()) != SAMPLE_FIELDS:
            raise ValueError(f'{manifest}: expected TSV header {SAMPLE_FIELDS}')
        for row in reader:
            if None in row or not all(row.values()):
                raise ValueError(f'{manifest}:{reader.line_num}: expected 3 nonempty fields')
            sample, tissue, filename = (row[field] for field in SAMPLE_FIELDS)
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', sample) or sample in samples:
                raise ValueError(f'{manifest}:{reader.line_num}: invalid or duplicate sample ID {sample!r}')
            tissue = tissue.replace(' ', '_')
            if not tissues.get(tissue):
                raise ValueError(f'{manifest}:{reader.line_num}: no tissue code for {tissue!r}')
            path = manifest.parent / filename
            if not path.is_file():
                raise FileNotFoundError(f'{manifest}:{reader.line_num}: PSYCHIC BED not found: {path}')
            samples[sample] = (tissue, path)
    if not samples:
        raise ValueError(f'{manifest}: no PSYCHIC samples')
    return samples


def hgnc_records(path):
    """Read Caitlin's approved-symbol export or the HGNC complete-set TSV."""
    with path.open(encoding='utf-8-sig', newline='') as src:
        rows = csv.DictReader(src, delimiter='\t')
        columns = set(rows.fieldnames or ())
        fields = next((names for names in HGNC_FIELDS if set(names) <= columns), None)
        if fields is None:
            raise ValueError(f'{path}: HGNC TSV missing required columns {HGNC_FIELDS}')
        for row in rows:
            if None in row or any(row[field] is None for field in fields):
                raise ValueError(f'{path}:{rows.line_num}: malformed HGNC row')
            status = (row.get('Status') or row.get('status') or 'Approved').strip()
            if status.casefold() != 'approved':
                continue
            hgnc, symbol, uniprot, ensg = (row[field].strip() for field in fields)
            if not re.fullmatch(r'HGNC:[0-9]+', hgnc) or not symbol:
                raise ValueError(f'{path}:{rows.line_num}: expected HGNC ID and approved symbol')
            yield hgnc, symbol, uniprot, ensg.split('.')[0]


def uniprot_records(path):
    """Only assign accessions with an unambiguous symbol and identity."""
    entries = defaultdict(lambda: defaultdict(set))
    with path.open(encoding='utf-8') as src:
        for number, line in enumerate(src, 1):
            if not line.strip():
                continue
            fields = line.rstrip('\r\n').split('\t', 2)
            if len(fields) != 3 or not all(fields):
                raise ValueError(f'{path}:{number}: expected UniProt accession, ID type and value')
            accession, kind, value = fields
            if kind in ('Gene_Name', 'HGNC', 'Ensembl'):
                entries[accession][kind].add(value.split('.')[0] if kind == 'Ensembl' else value)
    for accession, fields in entries.items():
        symbols, hgnc, ensg = fields['Gene_Name'], fields['HGNC'], fields['Ensembl']
        if len(symbols) == 1 and len(hgnc) <= 1 and len(ensg) <= 1:
            yield next(iter(hgnc), ''), next(iter(symbols)), accession, next(iter(ensg), '')


def v11_panther_lookup(path):
    lookup = defaultdict(set)
    with path.open(encoding='utf-8') as src:
        for number, line in enumerate(src, 1):
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) < 2 or not all(fields[:2]):
                raise ValueError(f'{path}:{number}: expected PANTHER long ID and Ensembl ID')
            long_id, ensg = fields[:2]
            lookup[ensg.split('.')[0]].add(long_id)
            for identifier in long_id.split('|')[1:]:
                if identifier.startswith('HGNC='):
                    lookup[identifier].add(long_id)
                elif identifier.startswith('UniProtKB='):
                    lookup[identifier.split('=', 1)[1]].add(long_id)
    if not lookup:
        raise ValueError(f'{path}: no PANTHER mappings')
    return lookup


def approve_symbol_links(records, panther_lookup, normalized_output):
    """Resolve approved symbols in HGNC, UniProt, Ensembl priority."""
    candidates = {}
    with normalized_output.open('w', encoding='utf-8', newline='') as dst:
        writer = csv.writer(dst, delimiter='\t', lineterminator='\n')
        writer.writerow(('HGNC ID', 'symbol', 'UniProt', 'Ensembl gene ID'))
        for hgnc, symbol, uniprot, ensg in records:
            writer.writerow((hgnc, symbol, uniprot, ensg))
            group = candidates.setdefault(symbol, [set(), set(), set()])
            if hgnc:
                group[0].add(hgnc.replace('HGNC:', 'HGNC=', 1))
            group[1].update(accession for accession in re.split(r'[|;,\s]+', uniprot) if accession)
            if ensg:
                group[2].add(ensg)
    if not candidates:
        raise ValueError('No eligible gene symbols in PSYCHIC ID mapping')
    approved = {}
    ambiguous = 0
    for symbol, groups in candidates.items():
        for identifiers in groups:
            matches = {hit for identifier in identifiers for hit in panther_lookup.get(identifier, ())}
            if matches:
                if len(matches) == 1:
                    approved[symbol] = next(iter(matches))
                else:
                    ambiguous += 1
                break
    print(f'PSYCHIC symbol mapping: {len(approved)} resolved, {ambiguous} ambiguous, '
          f'{len(candidates) - len(approved) - ambiguous} unmatched', flush=True)
    return set(candidates), approved


def idmapping_processing(id_output_file):
    import pandas as pd

    mapping = {}
    with open('heirarchicalTAD/UP000005640_9606.idmapping', 'r') as file:
        for line in file:
            line_split = line.strip().split('\t')
            if line_split[0] not in mapping:
                mapping[line_split[0]] = {}
            if line_split[1] == 'Gene_Name':
                mapping[line_split[0]]['Gene_Name'] = line_split[2]
            elif line_split[1] == 'HGNC':
                mapping[line_split[0]]['HGNC'] = line_split[2]
            elif line_split[1]== 'Ensembl':
                mapping[line_split[0]]['Ensembl'] = line_split[2].split('.')[0]

    df = pd.DataFrame(columns=['HGNC ID', 'symbol', 'UniProt', 'Ensembl gene ID'])
    count = 0
    for key, val in mapping.items():
        if ('Ensembl' in val) and ('HGNC' in val) and ('Gene_Name') in val:
            row = [val['HGNC'], val['Gene_Name'], key, val['Ensembl']]
            df.loc[count] = row
            count += 1
    df.to_csv(id_output_file, sep='\t', index=False)

def nonegvalues(input_file, output_file, out_file):
    with open(input_file, 'r') as bed_file, open(out_file, 'w') as tossed_out, open(output_file, 'w') as out:
        for line in bed_file:
            line_split = line.strip().split('\t')
            start = line_split[1]
            end = line_split[2]
            if int(start) < 0 or int(end) < 0:
                tossed_out.write(line)
            else:
                out.write(line)


def bedtoolIntersect(cred_file, eqtl_file, output_file):
    from pybedtools import BedTool

    cred_file_bedtoolFile = BedTool(cred_file)
    eqtl_file_bedtoolFile = BedTool(eqtl_file)

    intersection = cred_file_bedtoolFile.intersect(eqtl_file_bedtoolFile, wa=True, wb=True, f=0.9)
    with open(output_file, 'w') as out:
        for elt in intersection:
            out.write(str(elt))


def HGNC2PANTH(input_file, output_file, hgnc_file, unmatched_file, tissue_name, resolved=None):
    if resolved is None:
        candidates = {}
        with open(hgnc_file, 'r') as src:
            next(src)
            for line in src:
                hgnc, symbol, uniprot, ensg = line.strip().split('\t')
                hgncid = hgnc.split(':')[1]
                candidates[symbol] = ('HGNC=' + hgncid, uniprot, ensg)
        mapped = {}
        for symbol, identifiers in candidates.items():
            for identifier in identifiers:
                if identifier in panth:
                    mapped[symbol] = panth[identifier]
                    break
        known_symbols = candidates
    else:
        known_symbols, mapped = resolved

    with open(input_file, 'r') as input, open(output_file, 'w') as out, open(unmatched_file, 'w') as unmatched:
        for line in input:
            line = line.rstrip('\n')
            echr, estart, eend, enhID, pchr, pstart, pend, mix = line.strip().split('\t')
            mix_split = mix.split(':')
            gene = mix_split[0]
            pvalue = mix_split[2]

            if gene in mapped:
                panthid = mapped[gene]
                out.write(f'{echr}\t{estart}\t{eend}\t{enhID}\t{pchr}\t{pstart}\t{pend}\t{panthid}\t{pvalue}\t{tissue_name}\n')
            elif gene in known_symbols:
                unmatched.write(f'1\t{line}\n')
            else:
                unmatched.write(f'2\t{line}\n')


def reformat(input_file, output_file):
    hash = {}
    with open(input_file, 'r') as input:
        for line in input:
            echr, estart, eend, enhID, pchr, pstart, pend, gene, pval, tissue = line.strip().split('\t')
            break_ = f"{echr}\t{estart}\t{eend}\t{enhID}\t{gene}\t{tissue}\tTADinteractions\t{pval}"
            hash[break_] = 1

    with open(output_file, 'w') as out:
        for key in sorted(hash.keys()):
            out.write(key + '\n')


def tissuesReplace(input_file, output_file, tissue_map=None):
    '''
        Replace the tissues and cell types with their codes
    '''
    tissue_map = tissues if tissue_map is None else tissue_map
    with open(input_file, 'r') as tss_file, open(output_file, 'w') as out:
        for line in tss_file:
            line_split = line.strip().split('\t')
            enhID = line_split[3]
            gene = line_split[4]
            tissue = line_split[5]
            tissue_code = tissue_map.get(tissue, '')
            pval = line_split[-1]
            assay = 4
            out.write(f"{enhID}\t{gene}\t{tissue_code}\t{pval}\t{assay}\n")


def concatenate(input_files, output_file):
    '''
        makes a combined file for all tissues
    '''
    with open(output_file, 'w') as outfile:
        for file_name in input_files:
            with open(file_name, 'r') as infile:
                shutil.copyfileobj(infile, outfile)


def run_samples(root, manifest, hgnc, tissue_map):
    samples = load_samples(manifest, tissue_map)
    records = hgnc_records(hgnc) if hgnc else uniprot_records(Path('heirarchicalTAD/UP000005640_9606.idmapping'))
    normalized = root / 'resultsHGNC.txt'
    candidates = Path('heirarchicalTAD/pantherGeneCandidates.tsv')
    panther_source = candidates if candidates.is_file() else Path('pantherGeneList.txt')
    resolved = approve_symbol_links(records, v11_panther_lookup(panther_source), normalized)
    db_files = []
    for sample, (tissue, path) in samples.items():
        folder = root / 'samples' / sample
        folder.mkdir(parents=True, exist_ok=True)
        cleaned = folder / 'predictions.bed'
        intersected = folder / 'intersect.tsv'
        mapped = folder / 'mapped.tsv'
        formatted = folder / 'formatted.tsv'
        database = folder / 'links.tsv'
        nonegvalues(path, cleaned, folder / 'negative.tsv')
        bedtoolIntersect('CREbedDBenhancers_10092018', cleaned, intersected)
        HGNC2PANTH(intersected, mapped, normalized, folder / 'unmatched.tsv', tissue, resolved=resolved)
        reformat(mapped, formatted)
        tissuesReplace(formatted, database, tissue_map)
        db_files.append(database)
    concatenate(db_files, root / 'PSYCHIClinksDB')


if __name__ == "__main__":

    args = parser.parse_args()
    if args.hgnc and not args.samples:
        parser.error('--hgnc requires --samples')
    target_path = args.target_path
    os.makedirs(target_path, exist_ok=True)

    tissues = {}
    with open('tissuetable_10092018.txt', 'r') as tissue_file:
        for line in tissue_file:
            line_split = line.strip().split('\t')
            tissueID = line_split[0]
            tissue = line_split[1]
            tissue = tissue.replace(' ', '_')
            tissues[tissue] = tissueID

    if args.samples:
        run_samples(Path(target_path), args.samples, args.hgnc, tissues)
        raise SystemExit(0)

    panth = {}
    with open('pantherGeneList.txt', 'r') as panth_mapping:
        for line in panth_mapping:
            line_split = line.strip().split()
            longID = line_split[0]
            ensg = line_split[1]
            longID_split = longID.split('|')
            HGNC = longID_split[1]
            uniprotkb = longID_split[2].split('=')[1]
            panth[HGNC] = longID
            panth[uniprotkb] = longID
            panth[ensg] = longID

    id_output_file = os.path.join(target_path, 'resultsHGNC.txt')
    idmapping_processing(id_output_file)

    bed_files = glob.glob(os.path.join('heirarchicalTAD/data', '*'))
    if not bed_files:
        raise FileNotFoundError(
            'No hierarchical TAD input files found in heirarchicalTAD/data'
        )
    db_files = []

    for bed_file in bed_files:
        bed_file_split = bed_file.split('.')

        folder = os.path.basename(bed_file_split[0])
        if '_' in bed_file_split[0]:
            folder = folder.split('_')[1]
            
        folder = os.path.join(target_path, folder)

        tissue = os.path.basename(folder)
        file = os.path.basename(bed_file)
        if tissue in tissues:
            os.makedirs(folder, exist_ok=True)
            shutil.copy(bed_file, folder)

            nonegvalues(os.path.join(folder, file), os.path.join(folder, 'nn_' + file), os.path.join(folder, 'out'))
            file_name = os.path.splitext(file)[0]
            bedtoolIntersect('CREbedDBenhancers_10092018', os.path.join(folder, 'nn_' + file), os.path.join(folder, 'nn_' + file_name + '_intersect'))
            HGNC2PANTH(os.path.join(folder, 'nn_' + file_name + '_intersect'), os.path.join(folder, file_name + '_out'), id_output_file, os.path.join(folder, 'unmatched'), tissue)
            reformat(os.path.join(folder, file_name + '_out'), os.path.join(folder, 'intTADlinks_' + file_name))
            tissuesReplace(os.path.join(folder, 'intTADlinks_' + file_name), os.path.join(folder,  file_name + '_DB'))
            db_files.append(os.path.join(folder,  file_name + '_DB'))

    if not db_files:
        raise ValueError(
            'No hierarchical TAD input files matched the tissue table'
        )
    concatenate(db_files, os.path.join(target_path, 'PSYCHIClinksDB'))
