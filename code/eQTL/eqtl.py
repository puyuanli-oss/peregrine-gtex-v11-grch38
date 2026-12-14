import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import closing
import glob
import gzip
import math
import os
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
import tempfile

parser = argparse.ArgumentParser()
parser.add_argument('target_path')
parser.add_argument('--prepared-v11', type=Path, help='Directory of staged GTEx v11 significant pairs')

def split(file):
    '''
        splits input file by chromosome and creates 25 chromosome specific files
    '''
    chromosomes = ['chr' + str(x) for x in range(1, 23)]
    chromosomes.append('chrX')
    chromosomes.append('chrY')

    enh_file = open(file, 'r')
    enh_lines = enh_file.readlines()
    enh_file.close()

    file = os.path.basename(file)
    output_files = {chromosome: open(os.path.join(file.split('.')[0], chromosome + file), 'w') for chromosome in chromosomes}

    for line in enh_lines[1:]:
        variant_id = line.strip().split('\t')[0]
        chr = 'chr' + variant_id.split('_')[0]

        if chr in chromosomes:
            output_files[chr].write(line)

    for output_file in output_files.values():
        output_file.close()

def trim(file, output_file, tissue):
    """
    Select required columns and attach the source tissue.
    """
    import pandas as pd

    df = pd.read_csv(file, delimiter='\t', header=0)
    required = ['variant_id', 'gene_id', 'pval_nominal']
    missing = [column for column in required if column not in df.columns]
    if missing:
        raise ValueError(f"{file}: missing required columns: {', '.join(missing)}")

    new_df = df.loc[:, required].copy()
    new_df['tissue'] = tissue
    new_df.rename(columns={'variant_id': 'variant', 'gene_id': 'gene'}, inplace=True)
    new_df.to_csv(output_file, sep='\t', index=False)

def eqtl_process(input_file, output_file):
    '''
        rearranges the file into bed format
    '''
    eqtl_file = open(input_file, 'r')
    eqtl_lines = eqtl_file.readlines()
    eqtl_file.close()

    out = []
    for line in eqtl_lines[1:]:
        variant_id, gene_id, pval_nominal, tissue = line.strip().split('\t')
        variant_id_split = variant_id.split('_')
        chr = 'chr' + variant_id_split[0]
        start = variant_id_split[1]
        key = f"{chr}\t{start}\t{start}\t{variant_id}\t{gene_id}_{pval_nominal}"
        out.append(key + '_' + tissue)

    with open(output_file, 'w') as outfile:
        outfile.write("\n".join(out))

def pantherIDweed(input_file, output_file, leftover_file):
    '''
        removes any genes not found in PANTHER
    '''
    count1 = 0
    count2 = 0

    with open(input_file, 'r') as eqtl_file, open(output_file, 'w') as out, open(leftover_file, 'w') as leftover:
        for line in eqtl_file:
            one, two, three, four, five = line.strip().split('\t')
            three = five.split('.')[0]

            if three in panther_mapping:
                count1 += 1
                panther_three = panther_mapping[three]
                out.write(f"{one}\t{two}\t{two}\t{four}\t{five}\n")
            else:
                count2 += 1
                leftover.write(line)


def eliminateOverlap(input_file, output_file, overlap_file, unmatched_file):
    '''
        Eliminate any eQTL that are found in exons of their own genes
    '''
    hash = {}
    with open('eQTL/exons_genes.txt', 'r') as exon_file:
        for line in exon_file:
            line_split = line.strip().split('\t')
            chr = line_split[0]
            start = line_split[1]
            end = line_split[2]
            ensg = line_split[4].split('.')[0]
            line_key = f"{chr}\t{start}\t{end}\t{ensg}"
            if ensg not in hash:
                hash[ensg] = {}
            hash[ensg][line_key] = 1

    count1 = 0
    count2 = 0
    out_dict = {}
    overlap_dict = {}

    with open(input_file, 'r') as eqtl_file, open(unmatched_file, 'w') as unmatched:
        for line in eqtl_file:
            line = line.strip()
            one, two, three, four, five = line.split('\t')
            key = five.split('.')[0]
            if key in hash:
                for lock in sorted(hash[key].keys()):
                    chr, start, end, ensg = lock.split('\t')
                    two = int(two)
                    start = int(start)
                    end = int(end)

                    if two < start:
                        count1 += 1
                        out_dict[line] = 1
                    elif two > end:
                        count2 += 1
                        out_dict[line] = 1
                    else:
                        overlap_dict[line] = 1
            else:
                unmatched.write(line + '\n')

    with open(output_file, 'w') as out:
        for key in sorted(out_dict.keys()):
            out.write(key + '\n')

    with open(overlap_file, 'w') as overlap:
        for key in sorted(overlap_dict.keys()):
            overlap.write(key + '\n')

def bedtoolIntersect(cred_file, eqtl_file, output_file):
    '''
        see if any of the eQTL intersect with the enhancers
    '''
    from pybedtools import BedTool

    cred_file_bedtoolFile = BedTool(cred_file)
    eqtl_file_bedtoolFile = BedTool(eqtl_file)

    intersection = cred_file_bedtoolFile.intersect(eqtl_file_bedtoolFile, wa=True, wb=True)
    with open(output_file, 'w') as out:
        for elt in intersection:
            out.write(str(elt))

def eqtllinks(input_file, output_file):
    '''
        replace the ENSG IDs with PANTHER long IDs and replace tissue names with tissue IDs
    '''
    match = {}
    with open(input_file, 'r') as eqtl_file:
        for line in eqtl_file:
            chr, start, end, enhID, three, four, five, snp, geee = line.strip().split('\t')
            gene = geee.split('.')[0]
            tissue = geee.split('_')
            tissue.pop(0)
            pval = tissue.pop(0)
            tissue = '_'.join(tissue)
            match.setdefault(enhID, {}).setdefault(gene, {}).setdefault(snp, {}).setdefault(pval, {})[tissue] = 1

    with open(output_file, 'w') as out:
        for enhID in match:
            for gene in match[enhID]:
                for snp in match[enhID][gene]:
                    for pval in match[enhID][gene][snp]:
                        for tissue in match[enhID][gene][snp][pval]:
                            tiss = tissues[tissue]
                            if gene in panther_mapping:
                                out.write(f"{enhID}\t{panther_mapping[gene]}\t{snp}\t{pval}\t{tiss}\t2\n")

def linksDB(input_file, output_file):
    '''
        creates file that summarizes the eQTL information for each link
    '''
    hash = {}
    with open(input_file, 'r') as eqtl_file:
        for line in eqtl_file:
            enhID, panthID, eqtl, pvalue, tissue, assay = line.strip().split('\t')
            hash.setdefault(enhID, {}).setdefault(panthID, {}).setdefault(tissue, {})[eqtl] = 1

    with open(output_file, 'w') as out:
        out.write("enhancer\tgene\ttissue\tnumber_of_eQTL\tassay\n")
        for enh in sorted(hash.keys()):
            for gene in hash[enh]:
                for tis in sorted(hash[enh][gene].keys()):
                    count = len(hash[enh][gene][tis])
                    out.write(f"{enh}\t{gene}\t{tis}\t{count}\t{assay}\n")

def concatenate(input_files, output_file, skip_headers=False):
    '''
        makes a combined file for all tissues
    '''
    with open(output_file, 'w') as outfile:
        for index, file_name in enumerate(input_files):
            with open(file_name, 'r') as infile:
                if skip_headers and index > 0:
                    next(infile, None)
                outfile.write(infile.read())


PREPARED_V11_SUFFIX = ".signif_variant_gene_pairs.bed"
STABLE_GENE = re.compile(r"(ENSG[0-9]+)(?:\.[0-9]+)?(_PAR_Y)?")
V11_VARIANT = re.compile(r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)_([1-9][0-9]*)_[ACGTN]+_[ACGTN]+_b38")
TISSUE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*")
SUMMARY_HEADER = "enhancer\tgene\ttissue\tnumber_of_eQTL\tassay\n"
AUDIT_COLUMNS = (
    "input", "without_panther", "without_same_chromosome_annotation", "own_exon",
    "eligible", "enhancer_intersections", "links", "summary_rows",
)


def stable_gene_id(identifier):
    match = STABLE_GENE.fullmatch(identifier)
    if match is None:
        raise ValueError(f"invalid Ensembl gene ID {identifier!r}")
    return match.group(1) + (match.group(2) or "")


def load_v11_panther(path):
    mapping = {}
    with path.open(encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 2 or not fields[0]:
                raise ValueError(f"{path}:{number}: expected PANTHER ID and Ensembl gene ID")
            identifier = fields[1]
            if STABLE_GENE.fullmatch(identifier):
                mapping[stable_gene_id(identifier)] = fields[0]
    if not mapping:
        raise ValueError(f"{path}: no PANTHER mappings with Ensembl gene IDs")
    return mapping


def load_v11_tissues(path):
    tissues = {}
    with path.open(encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 2 or not all(fields):
                raise ValueError(f"{path}:{number}: expected tissue code and name")
            code, name = fields
            name = "_".join(name.split())
            if name in tissues and tissues[name] != code:
                raise ValueError(f"{path}:{number}: conflicting codes for tissue {name}")
            tissues[name] = code
    return tissues


def closed_exon_index(path):
    """Index merged 1-based closed exon intervals by stable gene and chromosome."""
    groups = defaultdict(list)
    with path.open(encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            fields = line.rstrip("\r\n").split("\t")
            try:
                chrom, start, end = fields[:3]
                start, end = int(start), int(end)
                gene = stable_gene_id(fields[4])
                if not chrom.startswith("chr") or start < 1 or end < start:
                    raise ValueError("invalid exon coordinates")
            except (ValueError, IndexError) as error:
                raise ValueError(f"{path}:{number}: expected a 1-based closed exon and Ensembl ID") from error
            groups[(gene, chrom)].append((start, end))

    index = {}
    for key, exons in groups.items():
        starts, ends = [], []
        for start, end in sorted(exons):
            if ends and start <= ends[-1] + 1:
                ends[-1] = max(ends[-1], end)
            else:
                starts.append(start)
                ends.append(end)
        index[key] = (starts, ends)
    if not index:
        raise ValueError(f"{path}: no exon records")
    return index


def prepared_pairs(path, tissue):
    """Verify that every staged point matches its native variant ID and source tissue."""
    suffix = "_" + tissue
    with path.open(encoding="utf-8") as source:
        for number, row in enumerate(source, 1):
            try:
                chrom, start, end, variant, payload = row.rstrip("\r\n").split("\t")
                position = int(start)
                record = V11_VARIANT.fullmatch(variant)
                if not record or position < 1 or position != int(end) or position != int(record[2]):
                    raise ValueError("inconsistent position or variant ID")
                expected_chrom = "chr" + ("M" if record[1] == "MT" else record[1])
                if chrom != expected_chrom or not payload.endswith(suffix):
                    raise ValueError("chromosome or tissue disagrees with staged metadata")
                gene, pvalue = payload.removesuffix(suffix).rsplit("_", 1)
                gene = stable_gene_id(gene)
                probability = float(pvalue)
                if not math.isfinite(probability) or not 0 <= probability <= 1:
                    raise ValueError("invalid nominal p-value")
            except ValueError as error:
                raise ValueError(f"{path}:{number}: invalid GTEx v11 prepared row: {error}") from error
            yield row.rstrip("\r\n"), chrom, position, variant, gene, pvalue


def filter_v11_pairs(path, tissue, panther, exons, bed, overlaps, unmatched):
    """Write true BED intervals only for eligible variant/gene pairs."""
    counts = Counter()
    for row, chrom, position, variant, gene, pvalue in prepared_pairs(path, tissue):
        counts["input"] += 1
        panther_id = panther.get(gene) or panther.get(gene.removesuffix("_PAR_Y"))
        if panther_id is None:
            counts["without_panther"] += 1
            continue
        intervals = exons.get((gene, chrom))
        if intervals is None:
            counts["without_same_chromosome_annotation"] += 1
            unmatched.write(row + "\n")
            continue
        starts, ends = intervals
        index = bisect_right(starts, position) - 1
        if index >= 0 and position <= ends[index]:
            counts["own_exon"] += 1
            overlaps.write(row + "\n")
            continue
        counts["eligible"] += 1
        # BED4 metadata keeps numeric scores and strands out of optional BED columns.
        bed.write(f"{chrom}\t{position - 1}\t{position}\t{variant}|{pvalue}|{panther_id}\n")
    if not counts["input"]:
        raise ValueError(f"{path}: no prepared significant-pair records")
    return counts


def _v11_intersection_rows(intersections, counts):
    for row in intersections:
        fields = row.rstrip("\r\n").split("\t")
        if len(fields) != 8 or not fields[7]:
            raise ValueError("eQTL enhancer intersection requires a headerless BED4 catalog")
        variant, pvalue, panther_id = fields[3].split("|", 2)
        counts["enhancer_intersections"] += 1
        yield fields[7], panther_id, variant, pvalue


def _write_v11_links(bed, catalog, database_path, tissue_code, counts, links, summary):
    """Deduplicate hits in a per-tissue database and count distinct variants."""
    with closing(sqlite3.connect(database_path)) as database:
        database.execute(
            "CREATE TABLE links (enhancer TEXT, gene TEXT, variant TEXT, pvalue TEXT, "
            "PRIMARY KEY (enhancer, gene, variant, pvalue)) WITHOUT ROWID"
        )
        if counts["eligible"]:
            with subprocess.Popen(
                ["bedtools", "intersect", "-a", str(bed), "-b", str(catalog), "-wa", "-wb"],
                stdout=subprocess.PIPE, text=True, encoding="utf-8",
            ) as intersection:
                try:
                    database.executemany(
                        "INSERT OR IGNORE INTO links VALUES (?, ?, ?, ?)",
                        _v11_intersection_rows(intersection.stdout, counts),
                    )
                    status = intersection.wait()
                except BaseException:
                    if intersection.poll() is None:
                        intersection.terminate()
                    raise
                if status:
                    raise subprocess.CalledProcessError(status, intersection.args)
            database.commit()

        for enhancer, gene, variant, pvalue in database.execute(
            "SELECT enhancer, gene, variant, pvalue FROM links ORDER BY enhancer, gene, variant, pvalue"
        ):
            links.write(f"{enhancer}\t{gene}\t{variant}\t{pvalue}\t{tissue_code}\t2\n")
            counts["links"] += 1
        summary.write(SUMMARY_HEADER)
        for enhancer, gene, count in database.execute(
            "SELECT enhancer, gene, COUNT(DISTINCT variant) FROM links "
            "GROUP BY enhancer, gene ORDER BY enhancer, gene"
        ):
            summary.write(f"{enhancer}\t{gene}\t{tissue_code}\t{count}\t2\n")
            counts["summary_rows"] += 1


def run_prepared_v11(source, target, reference=Path(".")):
    """Run the canonical v11 evidence pipeline on staged GRCh38 inputs."""
    source, target, reference = Path(source), Path(target), Path(reference)
    files = sorted(source.glob(f"*{PREPARED_V11_SUFFIX}"))
    if not files:
        raise FileNotFoundError(f"No prepared GTEx v11 inputs in {source}")
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise FileExistsError(f"GTEx v11 results require an empty or new directory: {target}")

    tissues = load_v11_tissues(reference / "tissuetable_10092018.txt")
    inputs = [(path.name.removesuffix(PREPARED_V11_SUFFIX), path) for path in files]
    tissue_codes = {}
    for tissue, path in inputs:
        if not path.is_file() or not TISSUE_NAME.fullmatch(tissue):
            raise ValueError(f"Invalid GTEx v11 tissue filename: {path}")
        if tissue not in tissues:
            raise ValueError(f"Missing GTEx v11 tissue code for {tissue!r} in tissuetable_10092018.txt")
        code = tissues[tissue]
        if code in tissue_codes:
            raise ValueError(f"GTEx v11 tissues {tissue_codes[code]!r} and {tissue!r} share tissue code {code!r}")
        tissue_codes[code] = tissue

    panther = load_v11_panther(reference / "pantherGeneList.txt")
    exons = closed_exon_index(reference / "eQTL" / "exons_genes.txt")
    catalog = reference / "CREbedDBenhancers_10092018"
    if shutil.which("bedtools") is None:
        raise FileNotFoundError("BEDTools is required for GTEx v11 enhancer intersections")

    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".eqtl-v11-", dir=target.parent) as temporary:
        temporary = Path(temporary)
        staged = temporary / "output"
        staged.mkdir()
        with (staged / "linksDBeqtl").open("w", encoding="utf-8") as full_links, \
                (staged / "linksDBnumeqtl").open("w", encoding="utf-8") as full_summary, \
                (staged / "eqtl_v11_audit.tsv").open("w", encoding="utf-8") as audit:
            full_summary.write(SUMMARY_HEADER)
            audit.write("tissue\t" + "\t".join(AUDIT_COLUMNS) + "\n")
            for tissue, path in inputs:
                tissue_dir = staged / tissue
                tissue_dir.mkdir()
                bed = temporary / "eligible.bed"
                database_path = temporary / "links.sqlite"
                with bed.open("w", encoding="utf-8") as eligible, \
                        (tissue_dir / "overlaps").open("w", encoding="utf-8") as overlaps, \
                        (tissue_dir / "unmatched").open("w", encoding="utf-8") as unmatched:
                    counts = filter_v11_pairs(path, tissue, panther, exons, eligible, overlaps, unmatched)
                links_path = tissue_dir / f"links_{tissue}_eqtl"
                summary_path = tissue_dir / f"linksnum_{tissue}_eqtl"
                with links_path.open("w", encoding="utf-8") as links, \
                        summary_path.open("w", encoding="utf-8") as summary:
                    _write_v11_links(bed, catalog, database_path, tissues[tissue], counts, links, summary)
                database_path.unlink()
                with links_path.open(encoding="utf-8") as rows:
                    shutil.copyfileobj(rows, full_links)
                with summary_path.open(encoding="utf-8") as rows:
                    next(rows)
                    shutil.copyfileobj(rows, full_summary)
                audit.write(tissue + "\t" + "\t".join(str(counts[key]) for key in AUDIT_COLUMNS) + "\n")
                print(f"GTEx v11 {tissue}: {counts['input']:,} pairs, {counts['links']:,} links", flush=True)
        staged.replace(target)


if __name__ == "__main__":
    args = parser.parse_args()

    if args.prepared_v11 is not None:
        run_prepared_v11(args.prepared_v11, args.target_path)
        raise SystemExit(0)

    target_path = args.target_path
    os.makedirs(target_path, exist_ok=True)

    panther_mapping = {}
    with open('pantherGeneList.txt', 'r') as pantherGene_file:
        for line in pantherGene_file:
            line_split = line.strip().split('\t')
            panth = line_split[0]
            ensg = line_split[1]
            panther_mapping[ensg] = panth

    tissues = {}
    with open('tissuetable_10092018.txt', 'r') as tissue_file:
        for line in tissue_file:
            line_split = line.strip().split('\t')
            tissueID = line_split[0]
            tissue = line_split[1]
            tissue = tissue.replace(' ', '_')
            tissues[tissue] = tissueID

    gene_pair_gz_files = glob.glob(os.path.join('eQTL', 'GTEx_Analysis_v7_eQTL', '*variant_gene_pairs.txt.gz'))
    if not gene_pair_gz_files:
        raise FileNotFoundError(
            'No eQTL input files found in eQTL/GTEx_Analysis_v7_eQTL '
            '(expected *variant_gene_pairs.txt.gz)'
        )
    links_files = []
    linksnum_files = []

    for gene_pair_gz_file in gene_pair_gz_files:

        # get tissue name from gz file and make a folder for it
        folder = os.path.basename(gene_pair_gz_file).split('.')[0]
        folder = os.path.join(target_path, folder)
        os.makedirs(folder, exist_ok=True)
        gene_pair_file = os.path.basename(gene_pair_gz_file).removesuffix('.gz')

        # extract the txt file from the zip file and place it in the created folder
        with gzip.open(gene_pair_gz_file, 'rb') as gz_file:
            content = gz_file.read()
        with open(os.path.join(folder, gene_pair_file), 'wb') as extracted_file:
            extracted_file.write(content)

        # split(os.path.join(folder, gene_pair_file))

        trim_infile = os.path.join(folder, gene_pair_file)
        trim_outfile = os.path.join(folder, 'newdata' + os.path.basename(trim_infile))
        tissue = gene_pair_file.split('.')[0]
        trim(trim_infile, trim_outfile, tissue)

        tissue_out = os.path.join(folder, tissue + '_eqtl')
        eqtl_process(trim_outfile, tissue_out)

        eqtl2_outfile = os.path.join(folder, tissue + '_eqtl2')
        overlaps_outfile = os.path.join(folder, 'overlaps')
        unmatched_outfile = os.path.join(folder, 'unmatched')
        eliminateOverlap(tissue_out, eqtl2_outfile, overlaps_outfile, unmatched_outfile)

        intersect_outfile = os.path.join(folder, tissue + '_intersect')
        crebedDBenhancers_file = 'CREbedDBenhancers_10092018'
        bedtoolIntersect(crebedDBenhancers_file, eqtl2_outfile, intersect_outfile)

        links_outfile = os.path.join(folder, 'links_' + tissue + '_eqtl')
        eqtllinks(intersect_outfile, links_outfile)

        links_files.append(links_outfile)

        linksnum_outfile = os.path.join(folder, 'linksnum_' + tissue + '_eqtl')
        linksDB(links_outfile, linksnum_outfile)

        linksnum_files.append(linksnum_outfile)

    linksDBeqtl_file = os.path.join(target_path, 'linksDBeqtl')
    concatenate(links_files, linksDBeqtl_file)
    linksDBnumeqtl_file = os.path.join(target_path, 'linksDBnumeqtl')
    concatenate(linksnum_files, linksDBnumeqtl_file, skip_headers=True)