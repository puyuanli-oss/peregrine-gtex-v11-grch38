#!/usr/bin/env python3
"""Stage GRCh38 inputs and run all four PEREGRINE evidence stages."""

import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from compare_link_outputs import ASSAYS, EQTL_DETAIL, EQTL_SUMMARY, read_keys

ROOT = Path(__file__).resolve().parent
CODE = ROOT / "code"
sys.path.insert(0, str(ROOT / "pre-processing"))

from preprocess import annotations_v11, grch38_convert, gtex_v11, reference_mappings

SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
REPORT_NAME = "preprocessing_manifest.json"


def file_path(base, value, label, directory=False):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label}: expected a file path")
    path = (base / value).resolve()
    if directory and path.is_dir():
        return path
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"{label}: expected a nonempty file at {path}")
    return path


def text_field(item, name, label):
    value = item.get(name)
    if not isinstance(value, str) or not value.strip() or any(ch in value for ch in "\t\r\n"):
        raise ValueError(f"{label}: expected a nonempty {name}")
    return value.strip()


def samples(config, key, tissues, base, tissue_field):
    values = config.get(key)
    if not isinstance(values, list) or not values:
        raise ValueError(f"{key}: supply at least one sample")
    seen = set()
    parsed = []
    for index, value in enumerate(values, 1):
        label = f"{key}[{index}]"
        if not isinstance(value, dict):
            raise ValueError(f"{label}: expected an object")
        sample_id = text_field(value, "sample_id", label)
        if not SAMPLE_ID.fullmatch(sample_id) or sample_id in seen:
            raise ValueError(f"{label}: invalid or duplicate sample_id {sample_id!r}")
        seen.add(sample_id)
        tissue = text_field(value, tissue_field, label).replace(" ", "_")
        if tissue not in tissues:
            raise ValueError(f"{label}: no tissue code for {tissue!r}")
        row = {"sample_id": sample_id, "tissue": tissue, **coordinate_source(value, base, label)}
        if key == "psychic" and str(value.get("species", "")).lower() not in ("human", "homo sapiens"):
            raise ValueError(f"{label}: the PSYCHIC sample must explicitly declare species human")
        if key == "chia":
            row["target_protein"] = text_field(value, "target_protein", label)
        parsed.append(row)
    return parsed


def coordinate_source(item, base, label):
    if not isinstance(item, dict):
        raise ValueError(f"{label}: expected an object containing path and assembly")
    conventions = ("bed", "one-based-closed")
    coordinates = item.get("coordinates", "bed")
    embedded = item.get("embedded_coordinates")
    if coordinates not in conventions or (embedded is not None and embedded not in conventions):
        raise ValueError(f"{label}: coordinate conventions must be bed or one-based-closed")
    return {
        "source": file_path(base, item.get("path"), f"{label}.path"),
        "assembly": grch38_convert.normalize_assembly(item.get("assembly")),
        "coordinates": coordinates, "embedded_coordinates": embedded,
    }


def load_tissues(path):
    tissues = {}
    with path.open(encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 2 or not fields[0].isdigit() or int(fields[0]) <= 0 or not fields[1].strip():
                raise ValueError(f"{path}:{number}: expected positive tissue code and tissue name")
            code, name = fields
            name = name.strip().replace(" ", "_")
            if name in tissues and tissues[name] != code:
                raise ValueError(f"{path}:{number}: conflicting code for {name!r}")
            tissues[name] = code
    if not tissues:
        raise ValueError(f"{path}: no tissue names")
    return tissues


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            checksum.update(chunk)
    return {"size": path.stat().st_size, "sha256": checksum.hexdigest()}


def write_tsv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def stage_track(row, kind, destination, rejects, lifter):
    path = row["source"]
    counts = grch38_convert.stage_intervals(
        path, destination, kind, row["assembly"], lifter=lifter, rejected=rejects,
        coordinates=row["coordinates"], embedded_coordinates=row["embedded_coordinates"],
    )
    if counts["kept"] == 0:
        raise ValueError(f"{kind}: no usable GRCh38 records in {path} ({counts})")
    return {
        "source": str(path), "source_assembly": row["assembly"],
        "source_coordinates": row["coordinates"], "embedded_coordinates": row["embedded_coordinates"],
        "target_assembly": "GRCh38", "counts": counts, **digest(path),
    }


def prepare(manifest, run):
    if run.exists():
        raise FileExistsError(f"Run directory already exists: {run}")
    base = manifest.resolve().parent
    config = json.loads(manifest.read_text(encoding="utf-8"))
    if not isinstance(config, dict):
        raise ValueError("The input manifest must be a JSON object")
    configured = {"gtf", "gtex", "panther", "tissues", "hgnc", "uniprot", "chain",
                  "enhancers", "psychic", "btad", "ttad", "chia"}
    unknown = set(config) - configured
    if unknown:
        raise ValueError(f"Unknown input manifest keys: {', '.join(sorted(unknown))}")
    gtf = file_path(base, config.get("gtf"), "gtf")
    gtex = file_path(base, config.get("gtex"), "gtex", directory=True)
    panther = file_path(base, config.get("panther", str(reference_mappings.BUNDLED_PANTHER)), "panther")
    tissue_path = file_path(base, config.get("tissues"), "tissues")
    tissues = load_tissues(tissue_path)
    if "hgnc" in config and "uniprot" in config:
        raise ValueError("Supply only one of hgnc (HGNC TSV) or uniprot (UniProt ID mapping)")
    mapping_type = "hgnc" if "hgnc" in config else "uniprot"
    mapping_path = file_path(base, config.get(mapping_type, str(reference_mappings.BUNDLED_UNIPROT)), mapping_type)
    reference_mappings.verify_bundled(panther)
    if mapping_type == "uniprot":
        reference_mappings.verify_bundled(mapping_path)
    enhancers = coordinate_source(config.get("enhancers"), base, "enhancers")
    psychic = samples(config, "psychic", tissues, base, "tissue")
    btad = samples(config, "btad", tissues, base, "tissue")
    ttad = samples(config, "ttad", tissues, base, "tissue")
    chia = samples(config, "chia", tissues, base, "cell_type")

    needs_chain = any(row["assembly"] == "GRCh37" for row in [enhancers, *psychic, *btad, *ttad, *chia])
    chain = file_path(base, config["chain"], "chain") if "chain" in config else None
    if needs_chain and chain is None:
        raise ValueError("GRCh37 sources require the human hg19-to-hg38 chain")
    lifter = grch38_convert.ChainLiftOver(chain) if needs_chain else None
    if lifter is not None:
        lifter.validate_human_builds()

    run.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".peregrine-prepare-", dir=run.parent) as temporary:
        work = Path(temporary) / "run"
        inputs = work / "prepared"
        rejects = work / "rejected"
        for directory in (
            inputs / "eQTL", inputs / "heirarchicalTAD/data", inputs / "chia_pet/mango",
            inputs / "tad/domains", inputs / "gtex_v11_pairs", rejects,
        ):
            directory.mkdir(parents=True)
        shutil.copyfile(manifest, work / "input_manifest.json")
        panther_counts, ensembl_pairs, hgnc_pairs = reference_mappings.stage_panther(
            panther, inputs / "pantherGeneList.txt",
            inputs / "heirarchicalTAD" / reference_mappings.CANDIDATE_NAME,
            rejects / "panther_ambiguous_ensg.tsv",
        )
        shutil.copyfile(tissue_path, inputs / "tissuetable_10092018.txt")
        mapping_counts = {"panther": panther_counts}
        if mapping_type == "hgnc":
            shutil.copyfile(mapping_path, inputs / "heirarchicalTAD/hgnc.tsv")
        else:
            mapping_counts["uniprot"] = reference_mappings.stage_uniprot(
                mapping_path, inputs / "heirarchicalTAD/UP000005640_9606.idmapping",
                ensembl_pairs, hgnc_pairs,
                require_agreement=(
                    panther == reference_mappings.BUNDLED_PANTHER
                    and mapping_path == reference_mappings.BUNDLED_UNIPROT
                ),
            )

        tracks = {"enhancers": stage_track(
            enhancers, "enhancer", inputs / "CREbedDBenhancers_10092018",
            rejects / "enhancers.tsv", lifter,
        )}
        psychic_rows = []
        tracks["psychic"] = {}
        for row in psychic:
            sample = row["sample_id"]
            name = f"data/{sample}.bed"
            tracks["psychic"][sample] = stage_track(
                row, "psychic", inputs / "heirarchicalTAD" / name, rejects / f"psychic-{sample}.tsv", lifter,
            )
            psychic_rows.append((sample, row["tissue"], name))
        write_tsv(inputs / "heirarchicalTAD/samples.tsv", ("sample_id", "tissue", "path"), psychic_rows)

        domain_rows = []
        for kind, group in (("btad", btad), ("ttad", ttad)):
            tracks[kind] = {}
            for row in group:
                sample = row["sample_id"]
                name = f"domains/{kind}-{sample}.bed"
                tracks[kind][sample] = stage_track(
                    row, kind, inputs / "tad" / name, rejects / f"{kind}-{sample}.tsv", lifter,
                )
                domain_rows.append((kind, sample, row["tissue"], name))
        write_tsv(inputs / "tad/samples.tsv", ("kind", "sample_id", "tissue", "path"), domain_rows)

        chia_rows = []
        tracks["chia"] = {}
        for row in chia:
            sample = row["sample_id"]
            name = f"mango/{sample}.mango"
            tracks["chia"][sample] = stage_track(
                row, "mango", inputs / "chia_pet" / name, rejects / f"chia-{sample}.tsv", lifter,
            )
            chia_rows.append((sample, row["tissue"], row["target_protein"], name))
        write_tsv(
            inputs / "chia_pet/samples.tsv", ("sample_id", "cell_type", "target_protein", "mango_file"),
            chia_rows,
        )
        annotation_counts = annotations_v11.prepare_annotations_v11(
            gtf, inputs / "pantherGeneList.txt", inputs / "eQTL/exons_genes.txt", inputs / "tad/TSSgenesbed",
        )
        gtex_counts = gtex_v11.prepare_gtex_v11(gtex, inputs / "gtex_v11_pairs")
        unknown_tissues = set(gtex_counts) - tissues.keys()
        if unknown_tissues:
            raise ValueError(f"GTEx v11 tissues missing from the crosswalk: {', '.join(sorted(unknown_tissues))}")
        tissue_codes = [tissues[name] for name in gtex_counts]
        if len(set(tissue_codes)) != len(tissue_codes):
            raise ValueError("GTEx v11 tissues must have distinct tissue codes")
        refs = {"gtf": gtf, "panther": panther, "tissues": tissue_path, mapping_type: mapping_path, "gtex": gtex}
        if chain is not None:
            refs["chain"] = chain
        references = {}
        for label, path in refs.items():
            references[label] = {"source": str(path)}
            if path.is_file():
                references[label].update(digest(path))
            else:
                references[label]["members"] = {
                    str(member.relative_to(path)): digest(member)
                    for member in sorted(path.rglob(f"*{gtex_v11.PARQUET_SUFFIX}")) if member.is_file()
                }
        report = {
            "schema": 1, "assembly": "GRCh38", "gtex_release": "v11",
            "mapping_type": mapping_type, "references": references, "tracks": tracks,
            "reference_mappings": mapping_counts,
            "annotations": annotation_counts, "gtex_pairs_per_tissue": gtex_counts,
            "prepared_files": {
                str(path.relative_to(inputs)): digest(path)
                for path in sorted(inputs.rglob("*")) if path.is_file()
            },
        }
        (work / REPORT_NAME).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        if run.exists():
            raise FileExistsError(f"Run directory already exists: {run}")
        work.rename(run)
    print(f"Prepared GRCh38 inputs and conversion audit in {run}", flush=True)


def check(run):
    inputs = run / "prepared"
    report = json.loads((run / REPORT_NAME).read_text(encoding="utf-8"))
    if (report.get("schema"), report.get("assembly"), report.get("gtex_release")) != (1, "GRCh38", "v11"):
        raise ValueError("Prepared run has an unsupported input report")
    if report.get("mapping_type") not in ("hgnc", "uniprot"):
        raise ValueError("Prepared run has an unsupported gene mapping source")
    actual = {str(path.relative_to(inputs)) for path in inputs.rglob("*") if path.is_file()}
    expected = report.get("prepared_files")
    if not isinstance(expected, dict) or not expected:
        raise ValueError("Prepared run has no file inventory")
    if actual != set(expected):
        differences = ", ".join(sorted(actual ^ set(expected)))
        raise ValueError(f"Prepared file inventory differs from the report: {differences}")
    for name, metadata in expected.items():
        if digest(inputs / name) != metadata:
            raise ValueError(f"Prepared file changed after validation: {name}")
    return report


def run_step(cwd, script, *arguments):
    print(f"Running {script.relative_to(CODE)}", flush=True)
    subprocess.run(
        [sys.executable, str(script), *(str(value) for value in arguments)], cwd=cwd, check=True,
    )


def validate_links(inputs, output):
    """Check all published assay rows against the staged reference IDs."""
    with (inputs / "CREbedDBenhancers_10092018").open(encoding="utf-8") as source:
        enhancers = {line.rstrip("\r\n").split("\t")[3] for line in source}
    with (inputs / "pantherGeneList.txt").open(encoding="utf-8") as source:
        genes = {line.split("\t", 1)[0] for line in source}
    psychic_genes = genes
    candidates = inputs / "heirarchicalTAD" / reference_mappings.CANDIDATE_NAME
    if candidates.is_file():
        with candidates.open(encoding="utf-8") as source:
            psychic_genes = {line.split("\t", 1)[0] for line in source}
    tissues = set(load_tissues(inputs / "tissuetable_10092018.txt").values())

    layouts = [EQTL_DETAIL, EQTL_SUMMARY, *(options[0] for name, options in ASSAYS.items() if name != "eQTL")]
    counts = {}
    for layout in layouts:
        path = output / layout.path
        if not path.is_file():
            raise FileNotFoundError(f"Missing expected evidence output: {layout.path}")
        if layout.header:
            with path.open(encoding="utf-8") as source:
                observed = tuple(source.readline().rstrip("\r\n").split("\t"))
            if observed != layout.header:
                raise ValueError(f"{layout.path}: missing expected header")
        count = 0
        eligible_genes = psychic_genes if layout.assay == "4" else genes
        for enhancer, gene, tissue in read_keys(path, layout):
            if enhancer not in enhancers or gene not in eligible_genes or tissue not in tissues:
                raise ValueError(f"{layout.path}: unknown enhancer, PANTHER gene or tissue ID: {enhancer}, {gene}, {tissue}")
            count += 1
        counts[layout.path] = count
    return counts


def process(run):
    results = run / "results"
    if results.exists():
        raise FileExistsError(f"Results already exist: {results}")
    report = check(run)
    inputs = run / "prepared"
    mapping_args = ()
    if report["mapping_type"] == "hgnc":
        mapping_args = ("--hgnc", inputs / "heirarchicalTAD/hgnc.tsv")
    spec = importlib.util.spec_from_file_location("peregrine_verifier", CODE / "verify_peregrine.py")
    verifier = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(verifier)
    verifier.check_environment("full", False)
    with tempfile.TemporaryDirectory(prefix=".peregrine-process-", dir=run) as temporary:
        output = Path(temporary) / "results"
        run_step(inputs, CODE / "eQTL/eqtl.py", output / "eQTL", "--prepared-v11", inputs / "gtex_v11_pairs")
        run_step(inputs, CODE / "heirarchicalTAD/heirarchicalTAD.py", output / "heirarchicalTAD",
                 "--samples", inputs / "heirarchicalTAD/samples.tsv", *mapping_args)
        run_step(inputs, CODE / "chia_pet/ChIA_PET.py", output / "chia_pet",
                 "--repo-root", inputs, "--manifest", inputs / "chia_pet/samples.tsv",
                 "--promoters", inputs / "tad/TSSgenesbed")
        for stage in verifier.TAD_STAGES:
            args = ()
            if stage == "TADorder":
                args = ("--samples", inputs / "tad/samples.tsv")
            elif stage == "cutdowntad":
                args = ("--chia-links", output / "chia_pet/linksDBchia")
            run_step(inputs, CODE / "tad" / f"{stage}.py", output / "tad", *args)
        counts = validate_links(inputs, output)
        (output / "link_counts.json").write_text(json.dumps(counts, indent=2) + "\n", encoding="utf-8")
        if results.exists():
            raise FileExistsError(f"Results already exist: {results}")
        output.rename(results)
    for name, count in counts.items():
        if count == 0:
            print(f"WARNING: no links in {name}; review input coverage and rejection logs", file=sys.stderr)
    print(f"GRCh38 PEREGRINE outputs: {results}", flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for command in ("prepare", "all"):
        sub = commands.add_parser(command)
        sub.add_argument("manifest", type=Path)
        sub.add_argument("run_directory", type=Path)
    for command in ("check", "process"):
        commands.add_parser(command).add_argument("run_directory", type=Path)
    args = parser.parse_args(argv)
    run = args.run_directory.resolve()
    try:
        if args.command in ("prepare", "all"):
            prepare(args.manifest.resolve(), run)
        if args.command in ("process", "all"):
            process(run)
        if args.command == "check":
            check(run)
            print(f"Verified prepared GRCh38 input inventory and checksums: {run}")
    except (OSError, EOFError, ValueError, RuntimeError, subprocess.CalledProcessError, ImportError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
