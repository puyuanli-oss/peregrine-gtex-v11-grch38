#!/usr/bin/env python3
"""Compare enhancer–gene–tissue links from a converted v7 run and a v11 run."""

import argparse
from contextlib import ExitStack, closing, contextmanager
from dataclasses import dataclass
import json
from pathlib import Path
import sqlite3
import sys
import tempfile


@dataclass(frozen=True)
class LinkFile:
    path: str
    fields: int
    tissue_column: int
    assay: str
    header: tuple = ()


EQTL_SUMMARY = LinkFile("eQTL/linksDBnumeqtl", 5, 2, "2", (
    "enhancer", "gene", "tissue", "number_of_eQTL", "assay",
))
EQTL_DETAIL = LinkFile("eQTL/linksDBeqtl", 6, 4, "2")
ASSAYS = {
    "eQTL": (EQTL_SUMMARY, EQTL_DETAIL),
    "PSYCHIC": (LinkFile("heirarchicalTAD/PSYCHIClinksDB", 5, 2, "4"),),
    "ChIA-PET": (LinkFile("chia_pet/linksDBchia", 4, 2, "1"),),
    "TAD": (LinkFile("tad/linksDBtad", 4, 2, "3"),),
}
KEY_FIELDS = ("enhancer_id", "panther_gene_id", "tissue_id", "assay")
MAP_HEADER = ("v7_enhancer_id", "v11_enhancer_id")


def tsv_rows(path):
    first_row = True
    with path.open(encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            if line.rstrip("\r\n") == "":
                continue
            fields = tuple(line.rstrip("\r\n").split("\t"))
            yield number, fields, first_row
            first_row = False


def load_enhancer_map(path):
    old_to_new = {}
    new_to_old = {}
    if path is None:
        return old_to_new, new_to_old
    for number, fields, first_row in tsv_rows(path):
        if first_row and fields == MAP_HEADER:
            continue
        if len(fields) != 2 or any(not field or any(ch.isspace() for ch in field) for field in fields):
            raise ValueError(f"{path}:{number}: expected two nonempty enhancer IDs separated by a tab")
        old, new = fields
        if old in old_to_new or new in new_to_old:
            raise ValueError(f"{path}:{number}: enhancer map must contain unique v7 and v11 IDs")
        old_to_new[old] = new
        new_to_old[new] = old
    if not old_to_new:
        raise ValueError(f"{path}: enhancer map is empty")
    return old_to_new, new_to_old


def association_root(root):
    root = Path(root)
    nested = root / "associations"
    has_direct_links = any(
        (root / candidate.path).is_file()
        for candidates in ASSAYS.values()
        for candidate in candidates
    )
    return nested if nested.is_dir() and not has_direct_links else root


def choose_link_file(root, candidates):
    for candidate in candidates:
        path = root / candidate.path
        if path.is_file():
            return path, candidate
    expected = " or ".join(candidate.path for candidate in candidates)
    raise FileNotFoundError(f"{root}: expected {expected}")


def read_keys(path, layout):
    for number, fields, first_row in tsv_rows(path):
        if first_row and fields == layout.header:
            continue
        if len(fields) != layout.fields or not all(fields):
            raise ValueError(f"{path}:{number}: expected {layout.fields} nonempty tab-separated fields")
        assay = fields[-1]
        if assay != layout.assay:
            raise ValueError(f"{path}:{number}: expected assay {layout.assay}, found {assay!r}")
        enhancer, gene = fields[:2]
        tissue = fields[layout.tissue_column]
        if any(ch.isspace() for field in (enhancer, gene, tissue) for ch in field):
            raise ValueError(f"{path}:{number}: whitespace in an enhancer ID, gene ID, or tissue ID")
        yield enhancer, gene, tissue


def load_links(database, path, layout, mask, remap=None):
    count = 0
    remapped = 0

    def records():
        nonlocal count, remapped
        for enhancer, gene, tissue in read_keys(path, layout):
            count += 1
            comparison_id = enhancer if remap is None else remap(enhancer)
            remapped += comparison_id != enhancer
            yield comparison_id, gene, tissue, mask

    with database:
        database.executemany(
            """
            INSERT INTO links VALUES (?, ?, ?, ?)
            ON CONFLICT(enhancer, gene, tissue) DO UPDATE
                SET presence = links.presence | excluded.presence
                WHERE links.presence != (links.presence | excluded.presence)
            """,
            records(),
        )
    return count, remapped


def compare_assay(database, assay_name, v7_file, v11_file, remap, sample_limit, differences):
    with database:
        database.execute("""
            CREATE TABLE links (
                enhancer TEXT, gene TEXT, tissue TEXT, presence INTEGER NOT NULL,
                PRIMARY KEY (enhancer, gene, tissue)
            ) WITHOUT ROWID
        """)
    v7_path, v7_layout = v7_file
    v11_path, v11_layout = v11_file
    v7_rows, v7_remapped = load_links(database, v7_path, v7_layout, 1, remap)
    v11_rows, _ = load_links(database, v11_path, v11_layout, 2)
    counts = dict(database.execute("SELECT presence, COUNT(*) FROM links GROUP BY presence"))
    v7_only, v11_only, shared = (counts.get(mask, 0) for mask in (1, 2, 3))
    union = v7_only + v11_only + shared

    examples = {"v7_only": [], "v11_only": []}
    for mask, side in ((1, "v7_only"), (2, "v11_only")):
        query = "SELECT enhancer, gene, tissue FROM links WHERE presence = ? ORDER BY enhancer, gene, tissue"
        limit = -1 if differences is not None else sample_limit
        rows = database.execute(query + " LIMIT ?", (mask, limit))
        for enhancer, gene, tissue in rows:
            key = (enhancer, gene, tissue, v7_layout.assay)
            if len(examples[side]) < sample_limit:
                examples[side].append(dict(zip(KEY_FIELDS, key)))
            if differences is not None:
                differences.write("\t".join((assay_name, side) + key) + "\n")

    return {
        "v7_file": v7_layout.path,
        "v11_file": v11_layout.path,
        "v7_rows": v7_rows,
        "v11_rows": v11_rows,
        "v7_remapped_rows": v7_remapped,
        "v7_unique": v7_only + shared,
        "v11_unique": v11_only + shared,
        "shared": shared,
        "v7_only": v7_only,
        "v11_only": v11_only,
        "jaccard": shared / union if union else None,
        "difference_examples": examples,
    }


def compare_results(v7_root, v11_root, *, enhancer_map=None, sample_limit=5, differences=None):
    if sample_limit < 0:
        raise ValueError("sample limit must be nonnegative")
    v7_root, v11_root = association_root(v7_root), association_root(v11_root)
    old_to_new, new_to_old = load_enhancer_map(Path(enhancer_map) if enhancer_map else None)
    observed_new = {}

    def remap(enhancer):
        mapped = old_to_new.get(enhancer, enhancer)
        # Check both explicit renames and collisions with IDs that retain their names.
        if mapped in new_to_old:
            first = observed_new.setdefault(mapped, enhancer)
            if first != enhancer:
                raise ValueError(f"v7 enhancer IDs {first!r} and {enhancer!r} both map to {mapped!r}")
        return mapped

    if differences is not None:
        differences.write("\t".join(("branch", "side") + KEY_FIELDS) + "\n")
    report = {
        "key_fields": KEY_FIELDS,
        "v7_results": str(v7_root),
        "v11_results": str(v11_root),
        "v7_enhancer_map": str(enhancer_map) if enhancer_map else None,
        "assays": {},
    }
    with tempfile.TemporaryDirectory(prefix="peregrine-compare-") as workspace:
        for assay_name, candidates in ASSAYS.items():
            v7_file = choose_link_file(v7_root, candidates)
            v11_file = choose_link_file(v11_root, candidates)
            db_path = Path(workspace) / "links.sqlite"
            with closing(sqlite3.connect(db_path)) as database:
                database.execute("PRAGMA cache_size = -32768")
                report["assays"][assay_name] = compare_assay(
                    database, assay_name, v7_file, v11_file, remap, sample_limit, differences,
                )
            db_path.unlink()
    return report


@contextmanager
def atomic_output(path):
    if path is None:
        yield None
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", newline="", dir=path.parent,
        prefix=f".{path.name}.", suffix=".partial", delete=False,
    ) as output:
        temporary = Path(output.name)
        try:
            yield output
            output.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def validate_destinations(args):
    input_paths = {
        (root / candidate.path).resolve()
        for root in map(association_root, (args.converted_v7, args.v11))
        for candidates in ASSAYS.values()
        for candidate in candidates
    }
    if args.v7_enhancer_map is not None:
        input_paths.add(args.v7_enhancer_map.resolve())
    destinations = [path.resolve() for path in (args.json, args.differences) if path is not None]
    if len(set(destinations)) != len(destinations) or input_paths.intersection(destinations):
        raise ValueError("report paths must be distinct from each other and from input files")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("converted_v7", type=Path, help="converted v7 result directory or extracted final_grch38 directory")
    parser.add_argument("v11", type=Path, help="v11 result directory")
    parser.add_argument("--json", type=Path, help="write the summary to this file")
    parser.add_argument("--differences", type=Path, help="write all branch-specific differences as TSV")
    parser.add_argument("--v7-enhancer-map", type=Path, help="optional two-column old-to-new TSV")
    parser.add_argument("--examples", type=int, default=5, help="sample size per branch and side (default 5)")
    args = parser.parse_args(argv)
    try:
        validate_destinations(args)
        with ExitStack() as output:
            differences = output.enter_context(atomic_output(args.differences))
            report_file = output.enter_context(atomic_output(args.json))
            report = compare_results(
                args.converted_v7, args.v11, enhancer_map=args.v7_enhancer_map,
                sample_limit=args.examples, differences=differences,
            )
            json.dump(report, report_file if report_file is not None else sys.stdout, indent=2)
            print(file=report_file if report_file is not None else sys.stdout)
    except (OSError, ValueError, sqlite3.Error) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
