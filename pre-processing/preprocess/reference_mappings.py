"""Prepare PANTHER and human UniProt lookups from local reference files."""

from collections import Counter, defaultdict
import gzip
import hashlib
from pathlib import Path
import re


DATA = Path(__file__).resolve().parents[2] / "reference-data"
BUNDLED_PANTHER = DATA / "panther_ensg_gene_list_20.tsv.gz"
BUNDLED_UNIPROT = DATA / "UP000005640_9606.idmapping.gz"
CANDIDATE_NAME = "pantherGeneCandidates.tsv"
BUNDLED_CHECKSUMS = {
    BUNDLED_PANTHER: "9a226fe12e27c634d61f263df4872aa9027f4fd2ceb6b8b9b6ccccc98098917f",
    BUNDLED_UNIPROT: "f97d055ee9c66a470aac9827c6e1e52681007e8a3fc063ad8ee0bc132ef4b9c6",
}
GENE = re.compile(r"(ENSG[0-9]+)(?:\.[0-9]+)?(_PAR_Y)?")
LONG_ID = re.compile(
    r"HUMAN\|(?:(HGNC=[0-9]+)|Ensembl=(ENSG[0-9]+(?:\.[0-9]+)?(?:_PAR_Y)?))"
    r"\|UniProtKB=([A-Z0-9]+(?:-[0-9]+)?)"
)
HGNC = re.compile(r"HGNC:[0-9]+")


def open_text(path):
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig")


def stable_gene(identifier):
    match = GENE.fullmatch(identifier)
    if not match:
        raise ValueError(f"Expected an Ensembl gene ID, found {identifier!r}")
    return match[1] + (match[2] or "")


def verify_bundled(path):
    expected = BUNDLED_CHECKSUMS.get(path)
    if expected is None:
        return
    checksum = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            checksum.update(block)
    if checksum.hexdigest() != expected:
        raise ValueError(f"Bundled reference checksum mismatch: {path}")


def stage_panther(path, canonical, candidates, ambiguity_report):
    by_gene = defaultdict(set)
    ensembl_pairs = set()
    hgnc_pairs = set()
    source_rows = 0
    with open_text(path) as source:
        for number, line in enumerate(source, 1):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            identity = LONG_ID.fullmatch(fields[0])
            if len(fields) < 2 or not identity:
                raise ValueError(f"{path}:{number}: expected a human PANTHER long ID and ENSG field")
            long_id = fields[0]
            hgnc, _, accession = identity.groups()
            source_rows += 1
            try:
                genes = {stable_gene(token.strip()) for token in fields[1].split(",")}
            except ValueError as error:
                raise ValueError(f"{path}:{number}: {error}") from error
            for gene in genes:
                by_gene[gene].add(long_id)
                ensembl_pairs.add((accession, gene))
            if hgnc:
                hgnc_pairs.add((accession, hgnc.replace("=", ":", 1)))

    counts = {
        "source_rows": source_rows,
        "expanded_pairs": sum(map(len, by_gene.values())),
        "distinct_ensg": len(by_gene),
        "ambiguous_ensg": sum(len(values) > 1 for values in by_gene.values()),
    }
    counts["canonical_ensg"] = counts["distinct_ensg"] - counts["ambiguous_ensg"]
    if not counts["canonical_ensg"]:
        raise ValueError(f"{path}: no unambiguous human Ensembl gene mappings")
    with canonical.open("w", encoding="utf-8", newline="\n") as genes, \
         candidates.open("w", encoding="utf-8", newline="\n") as sidecar, \
         ambiguity_report.open("w", encoding="utf-8", newline="\n") as ambiguous:
        ambiguous.write("ensembl_gene_id\tpanther_candidate\n")
        for gene, long_ids in sorted(by_gene.items()):
            for long_id in sorted(long_ids):
                row = f"{long_id}\t{gene}\n"
                sidecar.write(row)
                if len(long_ids) == 1:
                    genes.write(row)
                else:
                    ambiguous.write(f"{gene}\t{long_id}\n")
    return counts, ensembl_pairs, hgnc_pairs


def stage_uniprot(path, destination, ensembl_pairs, hgnc_pairs, *, require_agreement=False):
    """Validate and expand the mapping file for the existing PSYCHIC reader."""
    types = Counter()
    supported_ensg = set()
    supported_hgnc = set()
    with open_text(path) as source, destination.open("w", encoding="utf-8", newline="\n") as out:
        for number, line in enumerate(source, 1):
            row = line.rstrip("\r\n")
            fields = row.split("\t")
            if len(fields) != 3 or not all(fields):
                raise ValueError(f"{path}:{number}: expected UniProt accession, ID type and value")
            accession, kind, value = fields
            types[kind] += 1
            if kind == "NCBI_TaxID" and value != "9606":
                raise ValueError(f"{path}:{number}: expected human taxonomy ID 9606, found {value!r}")
            if kind == "HGNC":
                if not HGNC.fullmatch(value):
                    raise ValueError(f"{path}:{number}: invalid HGNC ID {value!r}")
                pair = (accession, value)
                if pair in hgnc_pairs:
                    supported_hgnc.add(pair)
            if kind == "Ensembl":
                try:
                    pair = (accession, stable_gene(value))
                except ValueError as error:
                    raise ValueError(f"{path}:{number}: {error}") from error
                if pair in ensembl_pairs:
                    supported_ensg.add(pair)
            out.write(row + "\n")
    required = {"Gene_Name", "HGNC", "Ensembl"} if require_agreement else {"Gene_Name"}
    if missing := required - types.keys():
        raise ValueError(f"{path}: missing UniProt mapping types {', '.join(sorted(missing))}")
    counts = {
        "rows": sum(types.values()),
        "human_taxonomy_rows": types["NCBI_TaxID"],
        "panther_accession_ensg_pairs_supported": len(supported_ensg),
        "panther_accession_ensg_pairs_unconfirmed": len(ensembl_pairs - supported_ensg),
        "panther_accession_hgnc_pairs_supported": len(supported_hgnc),
        "panther_accession_hgnc_pairs_unconfirmed": len(hgnc_pairs - supported_hgnc),
    }
    if require_agreement and (
        not types["NCBI_TaxID"] or ensembl_pairs != supported_ensg or hgnc_pairs != supported_hgnc
    ):
        raise ValueError(f"Bundled PANTHER and UniProt consistency check failed: {counts}")
    return counts
