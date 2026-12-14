"""Stage GTEx v11 cis-eQTL significant pairs without changing native variant IDs."""

from contextlib import closing, contextmanager
from pathlib import Path, PurePosixPath
import math
import re
import shutil
import tarfile
import tempfile


PARQUET_SUFFIX = ".v11.eQTLs.signif_pairs.parquet"
PREPARED_SUFFIX = ".signif_variant_gene_pairs.bed"
COLUMNS = ("variant_id", "phenotype_id", "pval_nominal")
TISSUE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*")
VARIANT = re.compile(r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)_([1-9][0-9]*)_[ACGTN]+_[ACGTN]+_b38")
GENE = re.compile(r"ENSG[0-9]+(?:\.[0-9]+)?(?:_PAR_Y)?")


def _prepared_row(variant_id, gene_id, pvalue, tissue):
    variant = VARIANT.fullmatch(variant_id) if isinstance(variant_id, str) else None
    if variant is None:
        raise ValueError(f"expected a primary-chromosome _b38 variant ID, got {variant_id!r}")
    if not isinstance(gene_id, str) or not GENE.fullmatch(gene_id):
        raise ValueError(f"expected a cis-eQTL Ensembl gene phenotype ID, got {gene_id!r}")
    if isinstance(pvalue, bool) or not isinstance(pvalue, (float, int)):
        raise ValueError(f"invalid nominal p-value: {pvalue!r}")
    if not math.isfinite(pvalue) or not 0 <= pvalue <= 1:
        raise ValueError(f"invalid nominal p-value: {pvalue!r}")
    chrom, position = variant.groups()
    if chrom == "MT":
        chrom = "M"
    return f"chr{chrom}\t{position}\t{position}\t{variant_id}\t{gene_id}_{pvalue}_{tissue}\n"


def _write_tissue(parquet_path, target, tissue):
    try:
        import pyarrow.parquet as parquet
    except ImportError as error:
        raise RuntimeError("GTEx v11 staging requires PyArrow. Install pre-processing/requirements-v11.txt.") from error

    with closing(parquet.ParquetFile(parquet_path)) as reader:
        missing = set(COLUMNS).difference(reader.schema_arrow.names)
        if missing:
            raise ValueError(f"{tissue}: missing Parquet columns: {', '.join(sorted(missing))}")
        count = 0
        with target.open("w", encoding="utf-8") as output:
            for batch in reader.iter_batches(columns=COLUMNS, batch_size=50_000):
                values = batch.to_pydict()
                for record in zip(*(values[name] for name in COLUMNS)):
                    count += 1
                    try:
                        output.write(_prepared_row(*record, tissue))
                    except ValueError as error:
                        raise ValueError(f"{tissue}, Parquet row {count}: {error}") from error
    if not count:
        raise ValueError(f"{tissue}: no significant-pair records")
    return count


def _tissues(items):
    """Associate each unique tissue with one member of the expected GTEx release."""
    result = {}
    for name, item in items:
        if not name.endswith(PARQUET_SUFFIX):
            continue
        tissue = name.removesuffix(PARQUET_SUFFIX)
        if not TISSUE.fullmatch(tissue):
            raise ValueError(f"invalid tissue name in {name!r}")
        if tissue in result:
            raise ValueError(f"multiple GTEx v11 significant-pair files for {tissue}")
        result[tissue] = item
    if not result:
        raise ValueError(f"no GTEx v11 significant-pair files ending in {PARQUET_SUFFIX!r}")
    return result.items()


@contextmanager
def _sources(source):
    if source.is_dir():
        paths = sorted(source.rglob(f"*{PARQUET_SUFFIX}"))
        entries = _tissues((path.name, path) for path in paths if path.is_file())
        yield entries, None
    else:
        try:
            with tarfile.open(source, "r:*") as archive:
                entries = _tissues(
                    (PurePosixPath(member.name).name, member) for member in archive if member.isfile()
                )
                yield entries, archive
        except tarfile.TarError as error:
            raise ValueError(f"Could not read GTEx v11 TAR: {source}") from error


def prepare_gtex_v11(source, outdir):
    """Accept a GTEx v11 TAR or extracted Parquet directory and return row counts by tissue.

    Equal start/end fields temporarily carry the 1-based variant position. Only the
    downstream enhancer intersection projects the first reference base into BED.
    The completed output directory is published together after all tissues pass.
    """
    source, outdir = Path(source), Path(outdir)
    if outdir.exists() and (not outdir.is_dir() or any(outdir.iterdir())):
        raise FileExistsError(f"GTEx v11 output must be an empty or new directory: {outdir}")
    outdir.parent.mkdir(parents=True, exist_ok=True)
    counts = {}
    with _sources(source) as (entries, archive):
        with tempfile.TemporaryDirectory(prefix=".gtex-v11-", dir=outdir.parent) as temporary:
            temporary = Path(temporary)
            staged = temporary / "prepared"
            staged.mkdir()
            for tissue, member in entries:
                if archive is None:
                    parquet_path = member
                else:
                    parquet_path = temporary / "input.parquet"
                    with archive.extractfile(member) as raw, parquet_path.open("wb") as extracted:
                        shutil.copyfileobj(raw, extracted, length=1024 * 1024)
                target = staged / (tissue + PREPARED_SUFFIX)
                counts[tissue] = _write_tissue(parquet_path, target, tissue)
                if archive is not None:
                    parquet_path.unlink()
            staged.replace(outdir)
    return dict(sorted(counts.items()))
