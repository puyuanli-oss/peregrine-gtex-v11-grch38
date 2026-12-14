"""Prepare boundary and linear TAD intervals for the shared overlap stages."""

import argparse
import csv
from math import ceil, floor
from pathlib import Path
import re
import sys
import tempfile


SAMPLE_COLUMNS = ("kind", "sample_id", "tissue", "path")
SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
OUTPUTS = {"btad": "bTADorder", "ttad": "tTADorder"}


def domain_rows(input_file, cell_type, kind, sample_id=None):
    with open(input_file, encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            try:
                chrom, start, end, location, pvalue = line.strip().split("\t")
                if kind == "btad":
                    left, right = location.split("___")[:2]
                    left_start, left_end = left.split("|")[2].split(":")[1].split("-")
                    right_start, right_end = right.split("|")[2].split(":")[1].split("-")
                    start = floor((int(left_start) + int(left_end)) / 2)
                    end = ceil((int(right_start) + int(right_end)) / 2)
            except (IndexError, ValueError) as error:
                raise ValueError(f"{input_file}:{number}: malformed {kind} interval") from error
            if sample_id is not None:
                # Intersections use this exact key to join enhancers to genes within one sample.
                location = f"{sample_id}::{location}"
            yield f"{chrom}\t{start}\t{end}\t{location}\t{pvalue}|{cell_type}\n"


def write_domains(output, input_file, cell_type, kind, sample_id=None):
    rows = domain_rows(input_file, cell_type, kind, sample_id)
    output.writelines(sorted(set(rows)) if kind == "btad" else rows)


def bTADoverlap(input_file, output_file, cell_type):
    rows = sorted(set(domain_rows(input_file, cell_type, "btad")))
    with open(output_file, "w", encoding="utf-8") as output:
        output.writelines(rows)


def tTADOverlap(input_file, output_file, cell_type):
    rows = list(domain_rows(input_file, cell_type, "ttad"))
    with open(output_file, "w", encoding="utf-8") as output:
        output.writelines(rows)


def load_samples(manifest):
    samples = []
    seen = set()
    with manifest.open(encoding="utf-8", newline="") as source:
        reader = csv.reader(source, delimiter="\t")
        if tuple(next(reader, ())) != SAMPLE_COLUMNS:
            raise ValueError(f"{manifest}: expected header " + "\t".join(SAMPLE_COLUMNS))
        for fields in reader:
            if len(fields) != 4 or not all(fields):
                raise ValueError(f"{manifest}:{reader.line_num}: expected four nonempty fields")
            kind, sample_id, tissue, file_path = fields
            if kind not in OUTPUTS or not SAMPLE_ID.fullmatch(sample_id) or (kind, sample_id) in seen:
                raise ValueError(f"{manifest}:{reader.line_num}: invalid TAD kind or invalid/duplicate sample ID")
            if "|" in tissue or any(char.isspace() for char in tissue):
                raise ValueError(f"{manifest}:{reader.line_num}: invalid tissue key {tissue!r}")
            path = manifest.parent / file_path
            if not path.is_file():
                raise FileNotFoundError(f"{manifest}:{reader.line_num}: no TAD file at {path}")
            samples.append((kind, sample_id, tissue, path))
            seen.add((kind, sample_id))
    if {sample[0] for sample in samples} != set(OUTPUTS):
        raise ValueError(f"{manifest}: supply at least one btad and one ttad sample")
    return samples


def prepare_samples(target_path, manifest):
    samples = load_samples(manifest)
    with tempfile.TemporaryDirectory(prefix=".tad-order-", dir=target_path) as temporary:
        work = Path(temporary)
        with (work / OUTPUTS["btad"]).open("w", encoding="utf-8") as boundary, \
                (work / OUTPUTS["ttad"]).open("w", encoding="utf-8") as linear:
            output = {"btad": boundary, "ttad": linear}
            for kind, sample, tissue, path in samples:
                write_domains(output[kind], path, tissue, kind, sample)
        for name in OUTPUTS.values():
            (work / name).replace(target_path / name)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target_path", type=Path)
    parser.add_argument("--samples", type=Path, help="TSV with kind, sample_id, tissue and path")
    args = parser.parse_args(argv)
    try:
        args.target_path.mkdir(parents=True, exist_ok=True)
        if args.samples is not None:
            prepare_samples(args.target_path, args.samples)
        else:
            bTADoverlap("tad/ENCFF274VJU.bed", args.target_path / "bTADorder", "Caki2")
            tTADOverlap("tad/ENCFF588KUZ.bed", args.target_path / "tTADorder", "Caki2")
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
