"""Prepare PEREGRINE exon and promoter inputs from an assembly-tagged GRCh38 GTF."""

import gzip
from pathlib import Path
import re
from tempfile import TemporaryDirectory


# GRCh38 primary chromosome sizes from the UCSC hg38 chrom.sizes table.
GRCH38_SIZES = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
}
BUILD_TOKEN = re.compile(r"(?<![A-Za-z0-9])(?:GRCh|hg)\d+(?![A-Za-z0-9])", re.IGNORECASE)
GENE_ID = re.compile(r"(ENSG\d+)(?:\.\d+)?(_PAR_Y)?")
GENE_ATTR = re.compile(r'(?:^|;\s*)gene_id "([^"]+)"')
BIOTYPE_ATTR = re.compile(r'(?:^|;\s*)gene_(?:type|biotype) "([^"]+)"')
TRANSCRIPT_ATTR = re.compile(r'(?:^|;\s*)transcript_id "([^"]+)"')
TAG_ATTR = re.compile(r'(?:^|;\s*)tag "([^"]+)"')
TSS_SOURCES = ("MANE_Select", "Ensembl_canonical", "upstream_transcript", "gene_feature")


def stable_gene_id(identifier):
    """Remove the annotation version while keeping distinct chrY PAR IDs."""
    match = GENE_ID.fullmatch(identifier)
    if match is None:
        raise ValueError(f"Invalid Ensembl gene ID: {identifier!r}")
    return match[1] + (match[2] or "")


def load_panther_genes(path):
    genes = set()
    with Path(path).open(encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 2 or not fields[0]:
                raise ValueError(f"{path}:{number}: expected PANTHER identifier and Ensembl gene")
            gene = fields[1]
            if GENE_ID.fullmatch(gene):
                if gene != stable_gene_id(gene):
                    raise ValueError(f"{path}:{number}: use stable unversioned Ensembl IDs in the PANTHER map")
                genes.add(gene)
    if not genes:
        raise ValueError(f"{path}: no stable Ensembl IDs in the PANTHER map")
    return genes


def grch38_features(path):
    """Read canonical chromosomal features and verify the GTF's build header."""
    opener = gzip.open if path.suffix == ".gz" else open
    builds = set()
    header_checked = False
    with opener(path, "rt", encoding="utf-8") as source:
        for number, raw_line in enumerate(source, 1):
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                if not header_checked:
                    builds.update(token.lower() for token in BUILD_TOKEN.findall(line))
                continue
            if not header_checked:
                if not builds or not builds <= {"grch38", "hg38"}:
                    found = ", ".join(sorted(builds)) or "no build declaration"
                    raise ValueError(f"{path}: expected a GRCh38 GTF header, found {found}")
                header_checked = True
            fields = line.split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{number}: expected nine GTF columns")
            contig, _, feature, left, right, _, strand, _, attrs = fields
            if feature not in ("gene", "transcript", "exon"):
                continue
            chrom = contig if contig.startswith("chr") else f"chr{contig}"
            if chrom not in GRCH38_SIZES:
                yield None
                continue
            context = f"{path}:{number}"
            try:
                start, end = int(left), int(right)
            except ValueError as error:
                raise ValueError(f"{context}: GTF coordinates must be integers") from error
            if not 1 <= start <= end <= GRCH38_SIZES[chrom] or strand not in ("+", "-"):
                raise ValueError(f"{context}: invalid GRCh38 interval or strand")
            gene = GENE_ATTR.search(attrs)
            if gene is None:
                raise ValueError(f"{context}: missing gene_id")
            yield chrom, feature, start, end, strand, stable_gene_id(gene[1]), attrs, context
    if not header_checked:
        raise ValueError(f"{path}: no GTF records")


def prepare_annotations_v11(gtf, panther, exons_path, promoters_path):
    """Write 1-based closed exon TSV and shared 0-based half-open promoter BED4.

    Transcript choice uses MANE Select, then Ensembl canonical, then the most
    upstream transcript. The gene feature is a fallback for genes without
    transcripts. All annotated canonical-chromosome exon rows are retained.
    """
    gtf, exons_path, promoters_path = map(Path, (gtf, exons_path, promoters_path))
    panther_genes = load_panther_genes(panther)
    tss_picks = {}
    audit = {
        "assembly": "GRCh38",
        "canonical_gene_rows": 0,
        "canonical_transcript_rows": 0,
        "exon_rows": 0,
        "excluded_noncanonical_feature_rows": 0,
        "promoters": 0,
        "clipped_promoters": 0,
        "zero_width_promoters": 0,
        "promoter_tss_sources": dict.fromkeys(TSS_SOURCES, 0),
    }
    exons_path.parent.mkdir(parents=True, exist_ok=True)
    promoters_path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=exons_path.parent) as exon_dir, TemporaryDirectory(dir=promoters_path.parent) as promoter_dir:
        temp_exons = Path(exon_dir) / "exon.tsv"
        temp_promoters = Path(promoter_dir) / "promoters.bed"
        with temp_exons.open("w", encoding="utf-8") as exons:
            for record in grch38_features(gtf):
                if record is None:
                    audit["excluded_noncanonical_feature_rows"] += 1
                    continue
                chrom, feature, start, end, strand, gene, attrs, context = record
                if feature == "exon":
                    biotype = BIOTYPE_ATTR.search(attrs)
                    kind = biotype[1] if biotype else "unknown"
                    exons.write(f"{chrom}\t{start}\t{end}\t-\t{gene}\t{kind}\tKNOWN\tLCIZ\n")
                    audit["exon_rows"] += 1
                    continue
                audit[f"canonical_{feature}_rows"] += 1
                if gene not in panther_genes:
                    continue
                tss = start if strand == "+" else end
                rank, transcript_id = 3, ""
                if feature == "transcript":
                    transcript = TRANSCRIPT_ATTR.search(attrs)
                    if transcript is None:
                        raise ValueError(f"{context}: missing transcript_id")
                    transcript_id = transcript[1]
                    tags = set(TAG_ATTR.findall(attrs))
                    rank = 2
                    if "MANE_Select" in tags:
                        rank = 0
                    elif "Ensembl_canonical" in tags:
                        rank = 1
                candidate = (rank, tss if strand == "+" else -tss, transcript_id, chrom, strand, tss)
                previous = tss_picks.get(gene)
                if previous is not None and previous[3:5] != candidate[3:5]:
                    raise ValueError(f"{context}: conflicting chromosome or strand for {gene}")
                if previous is None or candidate < previous:
                    tss_picks[gene] = candidate
        if not audit["exon_rows"] or not audit["canonical_gene_rows"]:
            raise ValueError(f"{gtf}: GRCh38 GTF needs canonical gene and exon records")
        intervals = []
        for gene, (rank, _, _, chrom, strand, tss) in tss_picks.items():
            start, end = (tss - 601, tss - 1) if strand == "+" else (tss, tss + 600)
            left, right = max(0, start), min(end, GRCH38_SIZES[chrom])
            if left == right:
                audit["zero_width_promoters"] += 1
                continue
            audit["clipped_promoters"] += (left, right) != (start, end)
            audit["promoter_tss_sources"][TSS_SOURCES[rank]] += 1
            intervals.append((chrom, left, right, gene))
        if not intervals:
            raise ValueError(f"{gtf}: no nonempty promoters with a PANTHER gene mapping")
        with temp_promoters.open("w", encoding="utf-8") as promoters:
            for chrom, start, end, gene in sorted(intervals):
                promoters.write(f"{chrom}\t{start}\t{end}\t{gene}\n")
        temp_exons.replace(exons_path)
        temp_promoters.replace(promoters_path)
    audit["promoters"] = len(intervals)
    audit["panther_genes_without_canonical_tss"] = len(panther_genes - tss_picks.keys())
    return audit
