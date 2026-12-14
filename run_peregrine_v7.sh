#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage: bash run_peregrine_v7.sh WORKSPACE COMMAND [legacy|v7]
Commands: download, check-downloads, preprocess, check-preprocessing,
          process, all, offline
Use legacy or v7 with process, all, or offline to select the exon/TSS inputs.
USAGE
}

if [[ $# -lt 2 || $# -gt 3 ]]; then usage >&2; exit 2; fi
work="$(cd -- "$1" && pwd -P)"
repo="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
pre="$repo/pre-processing"
source_code="$repo/code"
export PEREGRINE_WORKSPACE="$work"
raw="$work/data/raw"
prepared="$work/data/processed"
reference="$work/data/reference"
gtf="$raw/annotations/Homo_sapiens.GRCh37.87.gtf.gz"
python="$work/venv/bin/python"
command_name="$2"
profile="${3:-}"
human_psychic=(
    hES.enh_1e-4.bed hIMR90.enh_1e-4.bed lib25_GM12878.enh_1e-4.bed
    lib25_HMEC.enh_1e-4.bed lib25_HUVEC.enh_1e-4.bed lib25_IMR90.enh_1e-4.bed
    lib25_K562.enh_1e-4.bed lib25_KBM7.enh_1e-4.bed lib25_NHEK.enh_1e-4.bed
)

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
require_file() { [[ -f "$1" && -s "$1" ]] || die "Missing or empty file: $1"; }

case "$command_name" in
    process|all|offline)
        [[ "$profile" == legacy || "$profile" == v7 ]] ||
            die 'Select the legacy or v7 annotation profile.'
        ;;
    download|check-downloads|preprocess|check-preprocessing)
        [[ -z "$profile" ]] || die 'This command takes no annotation profile.'
        ;;
    *) usage >&2; exit 2 ;;
esac
[[ -x "$python" ]] || die "Missing Python environment: $python"
require_file "$pre/run_preprocess.sh"

download() (
    cd "$pre"
    "$python" -m preprocess.cli download --steps gtex,psychic,encode
    if [[ ! -s "$gtf" ]]; then
        mkdir -p "$(dirname "$gtf")"
        partial="$(mktemp "$gtf.partial.XXXXXX")"
        trap 'rm -f "$partial"' EXIT
        ensembl='https://ftp.ensembl.org/pub/grch37/release-87/gtf/homo_sapiens'
        curl --fail --location --retry 3 --connect-timeout 30 \
            "$ensembl/Homo_sapiens.GRCh37.87.gtf.gz" -o "$partial"
        gzip -t "$partial"
        mv "$partial" "$gtf"
    fi
)

audit() {
    "$python" - "$1" "$pre" "$raw" "$prepared" "$gtf" <<'PY'
import gzip
import re
import shutil
import sys
from pathlib import Path

mode, pre, raw, prepared, gtf = sys.argv[1:]
pre, raw, prepared, gtf = map(Path, (pre, raw, prepared, gtf))
sys.path.insert(0, str(pre))
from preprocess.download import ENCODE_DOMAIN_FILES, PSYCHIC_FILES

pairs = sorted((raw / "gtex/GTEx_Analysis_v7_eQTL").glob("*.v7.signif_variant_gene_pairs.txt.gz"))
human = [name for name in PSYCHIC_FILES if name.startswith(("hES.", "hIMR90.", "lib25_"))]


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def records(path):
    with path.open() as source:
        for line in source:
            if line.strip() and not line.startswith(("#", "track ", "browser ")):
                yield line.rstrip("\n").split("\t")


def check_intervals(path, min_columns, valid, exact=False):
    count = 0
    for count, row in enumerate(records(path), 1):
        enough = len(row) == min_columns if exact else len(row) >= min_columns
        try:
            ok = enough and valid(row, int(row[1]), int(row[2]))
        except ValueError:
            ok = False
        require(ok, f"{path}: invalid data row {count}")
    require(count > 0, f"{path}: no data rows")
    print(f"{count:>12,d}  {path}")


def nonempty(path):
    require(path.is_file() and path.stat().st_size > 0, f"Missing or empty: {path}")


require(len(pairs) == 48, f"Expected 48 GTEx V7 tissue files, found {len(pairs)}")
require(len(human) == 9, "Unexpected V7 human PSYCHIC inventory")

if mode == "downloads":
    with gzip.open(gtf, "rt") as source:
        metadata = []
        for line in source:
            if not line.startswith("#"):
                require(len(line.rstrip("\n").split("\t")) == 9, f"{gtf}: invalid first GTF record")
                break
            metadata.append(line)
        else:
            require(False, f"{gtf}: no GTF records")
        require(any(re.search(r"genome-build\s+GRCh37(?:\b|[.])", line) for line in metadata),
                f"{gtf}: missing GRCh37 genome-build header")
        with open("/dev/null", "w") as sink:
            shutil.copyfileobj(source, sink)
    print(f"GRCh37 GTF gzip checked: {gtf}")
    for pair in pairs:
        with gzip.open(pair, "rt") as source:
            columns = source.readline().split()
            require({"variant_id", "gene_id", "pval_nominal"} <= set(columns),
                    f"{pair}: missing GTEx columns")
            first = source.readline().split()
            variant_column = columns.index("variant_id")
            require(len(first) > variant_column and first[variant_column].endswith("_b37"),
                    f"{pair}: missing first b37 variant")
            with open("/dev/null", "w") as sink:
                shutil.copyfileobj(source, sink)
    print("48 GTEx V7 gzip files checked")
    for name in ENCODE_DOMAIN_FILES:
        check_intervals(raw / "encode" / name, 3, lambda row, start, end: 0 <= start <= end)
    for name in human:
        check_intervals(raw / "psychic" / name, 4, lambda row, start, end: start <= end)
    missing_mouse = [name for name in PSYCHIC_FILES if name not in human
                     and not (raw / "psychic" / name).is_file()]
    print(f"Mouse PSYCHIC files absent from archive: {len(missing_mouse)}; human run uses nine human files.")
elif mode == "preprocessing":
    ann = prepared / "annotations"
    check_intervals(ann / "exons_genes.txt", 8,
                    lambda row, start, end: row[0].startswith("chr") and 0 < start <= end,
                    exact=True)
    check_intervals(ann / "TSSgenesbed", 4,
                    lambda row, start, end: row[0].startswith("chr") and 0 < start == end,
                    exact=True)
    check_intervals(prepared / "promoters_600bp.bed", 4,
                    lambda row, start, end: row[0].startswith("chr") and
                    0 < end - start <= 600 and (end - start == 600 or start == 0),
                    exact=True)
    for pair in pairs:
        output = prepared / "eqtl" / (pair.name.removesuffix(".txt.gz") + ".bed")
        check_intervals(output, 5, lambda row, start, end: 0 < start == end and
                        row[0].startswith("chr") and row[3].endswith("_b37"), exact=True)
    for name in ENCODE_DOMAIN_FILES:
        check_intervals(prepared / "tad" / name, 3,
                        lambda row, start, end: row[0].startswith("chr") and 0 <= start < end)
    for name in human:
        keep = prepared / "psychic" / ("nn_" + name)
        toss = prepared / "psychic" / ("tossed_" + name)
        check_intervals(keep, 4, lambda row, start, end: 0 <= start <= end)
        require(toss.is_file(), f"Missing partition: {toss}")
        raw_total = sum(1 for _ in records(raw / "psychic" / name))
        partition_total = sum(1 for _ in records(keep)) + sum(1 for _ in records(toss))
        require(raw_total == partition_total, f"PSYCHIC record count failed: {name}")
    for name in ("genes_from_gtf.tsv", "exons_from_gtf.tsv"):
        nonempty(ann / name)
else:
    raise SystemExit(f"Unknown audit: {mode}")
PY
}

preprocess() (
    cd "$pre"
    "$python" -m unittest -v tests_preprocessing
    PYTHON="$python" bash run_preprocess.sh check
    PYTHON="$python" bash run_preprocess.sh all --offline --gtf "$gtf" --steps gtex,encode
    human_dir="$(mktemp -d "$work/psychic-human.XXXXXX")"
    clean_psychic_links() {
        for name in "${human_psychic[@]}"; do rm -f "$human_dir/$name"; done
        rmdir "$human_dir"
    }
    trap clean_psychic_links EXIT
    for name in "${human_psychic[@]}"; do
        require_file "$raw/psychic/$name"
        ln -s "$raw/psychic/$name" "$human_dir/$name"
    done
    PYTHON="$python" bash run_preprocess.sh psychic \
        --dir "$human_dir" --outdir "$prepared/psychic"
)

process() (
    require_file "$source_code/steps.sh"
    require_file "$source_code/chia_pet/ChIA_PET.py"
    require_file "$source_code/tissuetable_10092018.txt"
    annotations="$reference/legacy-annotations"
    if [[ "$profile" == v7 ]]; then annotations="$prepared/annotations"; fi
    for name in exons_genes.txt TSSgenesbed; do require_file "$annotations/$name"; done
    for name in CREbedDBenhancers_10092018 pantherGeneList.txt UP000005640_9606.idmapping \
            chia_pet/hg19genes.txt chia_pet/samples.tsv; do
        require_file "$reference/$name"
    done
    awk -F '\t' 'NF != 4 || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ ||
        $3 + 0 <= $2 + 0 || $4 == "" { exit 1 }' "$reference/CREbedDBenhancers_10092018" ||
        die "Enhancer catalog must be a headerless BED4 file."
    awk -F '\t' '$2 == "Gene_Name" { symbol = 1 } $2 == "HGNC" { hgnc = 1 }
        $2 == "Ensembl" { ensembl = 1 } END { exit !(symbol && hgnc && ensembl) }' \
        "$reference/UP000005640_9606.idmapping" ||
        die "UniProt map is missing Gene_Name, HGNC, or Ensembl rows."
    mkdir -p "$work/runs"
    run="$(mktemp -d "$work/runs/${profile}.XXXXXX")"
    staged="$run/code"
    results="$run/results"
    mkdir "$staged"
    cp -R "$source_code/." "$staged/"

    stage_file() {
        [[ ! -e "$2" && ! -L "$2" ]] || die "Expected source-only checkout, found $2"
        ln -s "$1" "$2"
    }
    stage_file "$work/venv" "$staged/venv"
    stage_file "$reference/CREbedDBenhancers_10092018" "$staged/CREbedDBenhancers_10092018"
    stage_file "$reference/pantherGeneList.txt" "$staged/pantherGeneList.txt"
    stage_file "$reference/UP000005640_9606.idmapping" "$staged/heirarchicalTAD/UP000005640_9606.idmapping"
    stage_file "$annotations/exons_genes.txt" "$staged/eQTL/exons_genes.txt"
    stage_file "$annotations/TSSgenesbed" "$staged/tad/TSSgenesbed"
    stage_file "$raw/gtex/GTEx_Analysis_v7_eQTL" "$staged/eQTL/GTEx_Analysis_v7_eQTL"
    for accession in ENCFF274VJU ENCFF588KUZ; do
        stage_file "$raw/encode/$accession.bed" "$staged/tad/$accession.bed"
    done
    mkdir -p "$staged/heirarchicalTAD/data"
    for name in "${human_psychic[@]}"; do
        stage_file "$raw/psychic/$name" "$staged/heirarchicalTAD/data/$name"
    done
    cd "$staged"
    manifest="$reference/chia_pet/samples.tsv"
    genes="$reference/chia_pet/hg19genes.txt"
    printf 'Run directory: %s\n' "$run"
    "$python" chia_pet/ChIA_PET.py "$results/chia_pet" \
        --manifest "$manifest" --genes "$genes" --check-inputs
    bash steps.sh "$results" --chia-manifest "$manifest" --chia-genes "$genes" \
        2>&1 | tee "$run/peregrine.log"
    for file in eQTL/linksDBeqtl eQTL/linksDBnumeqtl heirarchicalTAD/PSYCHIClinksDB \
            chia_pet/linksDBchia tad/linksDBtad; do
        require_file "$results/$file"
        wc -l "$results/$file"
    done
    awk -F '\t' 'NF != 4 || $4 != 1 { exit 1 }' "$results/chia_pet/linksDBchia" ||
        die "Unexpected ChIA-PET output schema."
    printf 'Results: %s\n' "$results"
)

case "$command_name" in
    download) download ;;
    check-downloads) audit downloads ;;
    preprocess) preprocess ;;
    check-preprocessing) audit preprocessing ;;
    process) audit downloads; audit preprocessing; process ;;
    all) download; audit downloads; preprocess; audit preprocessing; process ;;
    offline) audit downloads; preprocess; audit preprocessing; process ;;
esac
