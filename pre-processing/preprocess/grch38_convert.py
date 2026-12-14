"""Stage human GRCh38 intervals with a UCSC source-to-destination chain.

Output positions are zero-based and half-open, including ENCODE coordinate
strings. By default the input numbers use the same convention, matching how
the legacy TAD reader interprets them. An explicit input convention can
convert coordinates documented as one-based closed. A boundary TAD's outer
interval is the envelope of its two mapped boundaries. A MANGO record is kept
only when both of its anchors map uniquely. The caller supplies the assembly
and species provenance.
"""

import gzip
import math
import re
from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import accumulate
from pathlib import Path
from tempfile import NamedTemporaryFile


_BUILDS = {"grch37": "GRCh37", "hg19": "GRCh37", "grch38": "GRCh38", "hg38": "GRCh38"}
_COLUMNS = {"enhancer": 4, "psychic": 4, "btad": 5, "ttad": 5, "mango": 8}
_TAG = re.compile(r"([^|]+)\|([^|]+)\|([^:]+):([0-9]+)-([0-9]+)")
_CHROM = re.compile(r"[A-Za-z0-9_.-]+")
_COORDINATES = {"bed", "one-based-closed"}
_PRIMARY = tuple(f"chr{chrom}" for chrom in (*range(1, 23), "X", "Y", "M"))
# UCSC goldenPath/{hg19,hg38}/bigZips/{hg19,hg38}.chrom.sizes.
_HG19 = dict(zip(_PRIMARY, (
    249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
    159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
    115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
    59128983, 63025520, 48129895, 51304566, 155270560, 59373566, 16571,
)))
_HG38 = dict(zip(_PRIMARY, (
    248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
    159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
    114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
    58617616, 64444167, 46709983, 50818468, 156040895, 57227415, 16569,
)))


def _open_text(path):
    if Path(path).suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def normalize_assembly(value):
    """Return a canonical assembly name for a supported UCSC or GRC alias."""
    try:
        return _BUILDS[value.lower()]
    except (AttributeError, KeyError) as error:
        raise ValueError(f"Unsupported human assembly: {value!r}") from error


def _chromosome(value):
    if not _CHROM.fullmatch(value):
        raise ValueError("invalid_chromosome")
    if value in {"MT", "chrMT"}:
        return "chrM"
    return value if value.startswith("chr") else f"chr{value}"


@dataclass(frozen=True)
class LiftedInterval:
    chrom: str
    start: int
    end: int
    strand: str = "+"

    def bed(self):
        return [self.chrom, str(self.start), str(self.end)]


class UnmappedInterval(ValueError):
    """An interval has no usable mapping or more than one distinct mapping."""


@dataclass
class _Chain:
    start: int
    end: int
    chrom: str
    size: int
    strand: str
    blocks: list

    def __post_init__(self):
        self.starts = [block[0] for block in self.blocks]

    def lift(self, start, end, min_match):
        first = bisect_right(self.starts, start) - 1
        last = bisect_right(self.starts, end - 1) - 1
        source_start, source_end, query_start = self.blocks[first]
        last_start, last_end, last_query = self.blocks[last]
        if start >= source_end or end > last_end:
            return None
        matched = (min(source_end, end) - start)
        if last != first:
            matched += end - last_start
            for i in range(first + 1, last):
                block_start, block_end, _ = self.blocks[i]
                matched += block_end - block_start
        if matched / (end - start) < min_match:
            return None
        query_left = query_start + (start - source_start)
        query_right = last_query + (end - last_start)
        if self.strand == "-":
            query_left, query_right = self.size - query_right, self.size - query_left
        return LiftedInterval(self.chrom, query_left, query_right, self.strand)


@dataclass
class _ChainHeader:
    source: str
    source_size: int
    source_start: int
    source_end: int
    target: str
    target_size: int
    target_strand: str
    target_start: int
    target_end: int

    @classmethod
    def parse(cls, fields):
        if len(fields) != 13 or fields[0] != "chain":
            raise ValueError("expected a UCSC chain header")
        _, score, t_name, t_size, t_strand, ts, te, q_name, q_size, q_strand, qs, qe, ident = fields
        int(score), int(ident)
        t_size, ts, te, q_size, qs, qe = map(int, (t_size, ts, te, q_size, qs, qe))
        if t_strand != "+" or q_strand not in {"+", "-"}:
            raise ValueError("unsupported chain orientation")
        if not 0 <= ts < te <= t_size or not 0 <= qs < qe <= q_size:
            raise ValueError("invalid chain range")
        return cls(_chromosome(t_name), t_size, ts, te, _chromosome(q_name), q_size, q_strand, qs, qe)


class ChainLiftOver:
    """Map intervals through single chains with mapped endpoints and sufficient aligned coverage.

    Chain target (t) coordinates refer to the input assembly and query (q)
    coordinates refer to the output assembly. Distinct possible mappings are
    discarded. A uniquely mapped interval can span alignment gaps, but both
    endpoint bases must align and the aligned fraction must meet min_match.
    """

    def __init__(self, chain_path, min_match=0.95):
        if not 0 < min_match <= 1:
            raise ValueError("min_match must be in (0, 1]")
        self.min_match = min_match
        self.source_sizes = {}
        self.target_sizes = {}
        chains = defaultdict(list)
        for header, blocks in self._read_chains(chain_path):
            if (self.source_sizes.setdefault(header.source, header.source_size) != header.source_size
                    or self.target_sizes.setdefault(header.target, header.target_size) != header.target_size):
                raise ValueError(f"{chain_path}: conflicting chromosome sizes in chain headers")
            chains[header.source].append(_Chain(
                header.source_start, header.source_end, header.target,
                header.target_size, header.target_strand, blocks,
            ))
        if not chains:
            raise ValueError(f"{chain_path}: no UCSC chains found")
        self.index = {}
        for chrom, options in chains.items():
            options.sort(key=lambda chain: chain.start)
            starts = [option.start for option in options]
            largest_ends = list(accumulate((option.end for option in options), max))
            self.index[chrom] = (starts, largest_ends, options)

    def validate_human_builds(self):
        """Check chr1 plus all primary nuclear chromosome lengths present in the chain."""
        expected = (_HG19["chr1"], _HG38["chr1"])
        actual = (self.source_sizes.get("chr1"), self.target_sizes.get("chr1"))
        if actual != expected:
            raise ValueError(
                "Expected a GRCh37-to-GRCh38 chain with chr1 lengths "
                f"{expected}, found {actual}"
            )
        for observed, reference in ((self.source_sizes, _HG19), (self.target_sizes, _HG38)):
            for chrom in observed.keys() & reference.keys() - {"chrM"}:
                if observed[chrom] != reference[chrom]:
                    raise ValueError(f"Unexpected {chrom} length in chain: {observed[chrom]}")

    @staticmethod
    def _read_chains(path):
        header = None
        with _open_text(path) as source:
            for number, line in enumerate(source, 1):
                fields = line.split()
                if not fields or fields[0].startswith("#"):
                    continue
                try:
                    if header is None:
                        header = _ChainHeader.parse(fields)
                        source_pos = header.source_start
                        query_pos = header.target_start
                        blocks = []
                        continue
                    if len(fields) not in {1, 3}:
                        raise ValueError("expected a chain alignment block")
                    size = int(fields[0])
                    if size <= 0 or source_pos + size > header.source_end or query_pos + size > header.target_end:
                        raise ValueError("invalid chain block size")
                    blocks.append((source_pos, source_pos + size, query_pos))
                    source_pos += size
                    query_pos += size
                    if len(fields) == 1:
                        if (source_pos, query_pos) != (header.source_end, header.target_end):
                            raise ValueError("chain endpoint does not match its header")
                        yield header, blocks
                        header = None
                    else:
                        dt, dq = map(int, fields[1:])
                        if min(dt, dq) < 0:
                            raise ValueError("negative chain gap")
                        source_pos += dt
                        query_pos += dq
                except ValueError as error:
                    raise ValueError(f"{path}:{number}: {error}") from error
        if header is not None:
            raise ValueError(f"{path}: missing final chain block")

    def lift(self, chrom, start, end):
        """Return the unique lifted interval or raise UnmappedInterval."""
        region = _interval(chrom, start, end)
        starts, largest_ends, chains = self.index.get(region.chrom, ((), (), ()))
        i = bisect_right(starts, region.start) - 1
        match = None
        while i >= 0 and largest_ends[i] >= region.end:
            chain = chains[i]
            i -= 1
            if chain.end < region.end:
                continue
            candidate = chain.lift(region.start, region.end, self.min_match)
            if candidate is None:
                continue
            if match is not None and match != candidate:
                raise UnmappedInterval("ambiguous_mapping")
            match = candidate
        if match is None:
            raise UnmappedInterval("unmapped_interval")
        return match


def _interval(chrom, start, end):
    try:
        start, end = int(start), int(end)
    except ValueError as error:
        raise ValueError("invalid_interval") from error
    if min(start, end) < 0:
        raise ValueError("negative_coordinate")
    if end <= start:
        raise ValueError("invalid_interval")
    return LiftedInterval(_chromosome(chrom), start, end)


def _source_interval(fields, coordinates, sizes):
    chrom, start, end = fields
    if coordinates == "one-based-closed":
        try:
            start = int(start) - 1
        except ValueError as error:
            raise ValueError("invalid_interval") from error
    interval = _interval(chrom, start, end)
    if interval.chrom in sizes and interval.end > sizes[interval.chrom]:
        raise ValueError("coordinate_exceeds_chromosome_length")
    return interval


def _coordinate_tag(name, source_assembly, parse_interval):
    match = _TAG.fullmatch(name)
    if match is None:
        raise ValueError("invalid_tad_coordinate_tag")
    identifier, build, chrom, start, end = match.groups()
    if _BUILDS.get(build.lower()) != source_assembly:
        raise ValueError("tad_assembly_mismatch")
    return identifier, parse_interval((chrom, start, end))


def _target_tag(identifier, interval):
    return f"{identifier}|hg38|{interval.chrom}:{interval.start}-{interval.end}"


def _convert_btad(fields, outer, mapper, source_assembly, parse_tag_interval):
    names = fields[3].split("___")
    if len(names) != 2:
        raise ValueError("invalid_boundary_pair")
    left_id, left = _coordinate_tag(names[0], source_assembly, parse_tag_interval)
    right_id, right = _coordinate_tag(names[1], source_assembly, parse_tag_interval)
    if outer.chrom != left.chrom or left.chrom != right.chrom or left.end > right.start:
        raise ValueError("incoherent_source_boundaries")
    new_left, new_right = mapper(left), mapper(right)
    if new_left.chrom != new_right.chrom or new_left.strand != new_right.strand:
        raise ValueError("incoherent_mapped_boundaries")
    if new_left.strand == "-":
        new_left, new_right = new_right, new_left
        left_id, right_id = right_id, left_id
    if new_left.end > new_right.start:
        raise ValueError("incoherent_mapped_boundaries")
    name = f"{_target_tag(left_id, new_left)}___{_target_tag(right_id, new_right)}"
    return [new_left.chrom, str(new_left.start), str(new_right.end), name, fields[4]]


def _convert_ttad(fields, outer, mapper, source_assembly, parse_tag_interval):
    identifier = fields[3]
    if "|" in identifier:
        identifier, original = _coordinate_tag(identifier, source_assembly, parse_tag_interval)
        if original != outer:
            raise ValueError("inconsistent_tad_interval")
    lifted = mapper(outer)
    return lifted.bed() + [_target_tag(identifier, lifted), fields[4]]


def _convert_mango(fields, first, mapper, parse_interval):
    second = parse_interval(fields[3:6])
    if any("-" in value.chrom for value in (first, second)):
        raise ValueError("invalid_mango_chromosome")
    try:
        count, pval = int(fields[6]), float(fields[7])
    except ValueError as error:
        raise ValueError("invalid_mango_score") from error
    if count < 0 or not math.isfinite(pval) or not 0 <= pval <= 1:
        raise ValueError("invalid_mango_score")
    mapped_first, mapped_second = mapper(first), mapper(second)
    if any("-" in value.chrom for value in (mapped_first, mapped_second)):
        raise ValueError("invalid_mango_chromosome")
    return mapped_first.bed() + mapped_second.bed() + fields[6:]


def _convert(fields, kind, mapper, source_assembly, parse_interval, parse_tag_interval):
    if len(fields) != _COLUMNS[kind] or not all(fields):
        raise ValueError("invalid_field_count_or_empty_field")
    first = parse_interval(fields[:3])
    if kind == "btad":
        return _convert_btad(fields, first, mapper, source_assembly, parse_tag_interval)
    if kind == "ttad":
        return _convert_ttad(fields, first, mapper, source_assembly, parse_tag_interval)
    if kind == "mango":
        return _convert_mango(fields, first, mapper, parse_interval)
    return mapper(first).bed() + fields[3:]


def stage_intervals(source, destination, kind, source_assembly, *,
                    lifter=None, rejected=None, coordinates="bed", embedded_coordinates=None):
    """Write accepted GRCh38 records and optional tab-separated rejection details.

    Input and destination may not alias each other. In GRCh38 mode the records
    are validated and chromosome names are normalized without using a chain.
    Input coordinates use BED or one-based closed notation. The ENCODE names
    use the same convention unless embedded_coordinates is supplied.
    The two output pathnames are replaced when the conversion completes. A
    rejection record has line number, reason, and the original input text.
    """
    assembly = normalize_assembly(source_assembly)
    if kind not in _COLUMNS:
        raise ValueError(f"Unknown interval format: {kind!r}")
    if assembly == "GRCh37" and lifter is None:
        raise ValueError("GRCh37 interval inputs require a source-to-GRCh38 chain")
    if embedded_coordinates is None:
        embedded_coordinates = coordinates
    if coordinates not in _COORDINATES or embedded_coordinates not in _COORDINATES:
        raise ValueError("Coordinates must be 'bed' or 'one-based-closed'")
    if assembly == "GRCh37":
        sizes = {**_HG19, **lifter.source_sizes}

        def mapper(interval):
            return lifter.lift(interval.chrom, interval.start, interval.end)
    else:
        sizes = _HG38

        def mapper(interval):
            return interval

    def parse_interval(parts):
        return _source_interval(parts, coordinates, sizes)

    def parse_tag_interval(parts):
        return _source_interval(parts, embedded_coordinates, sizes)

    source, destination = Path(source), Path(destination)
    rejected = Path(rejected) if rejected is not None else None
    paths = [p for p in (source, destination, rejected) if p is not None]
    if len({p.resolve() for p in paths}) != len(paths):
        raise ValueError("Input, staged output and rejection paths must be distinct")
    counts = Counter(kept=0, rejected=0, skipped=0)
    temporary = {}
    try:
        with _open_text(source) as inputs:
            for path in (destination, rejected):
                if path is not None:
                    path.parent.mkdir(parents=True, exist_ok=True)
                    temporary[path] = NamedTemporaryFile(
                        mode="w", encoding="utf-8", dir=path.parent, delete=False,
                    )
            accepted = temporary[destination]
            report = temporary.get(rejected)
            if report is not None:
                report.write("line_number\treason\toriginal_record\n")
            for number, line in enumerate(inputs, 1):
                line = line.rstrip("\r\n")
                if not line.strip() or line.startswith(("#", "track ", "browser ")):
                    counts["skipped"] += 1
                    continue
                try:
                    fields = _convert(
                        line.split("\t"), kind, mapper, assembly, parse_interval, parse_tag_interval,
                    )
                except ValueError as error:
                    reason = str(error)
                    counts["rejected"] += 1
                    counts[reason] += 1
                    if report is not None:
                        report.write(f"{number}\t{reason}\t{line}\n")
                else:
                    accepted.write("\t".join(fields) + "\n")
                    counts["kept"] += 1
        for path, handle in temporary.items():
            handle.close()
            Path(handle.name).replace(path)
    finally:
        for handle in temporary.values():
            handle.close()
            Path(handle.name).unlink(missing_ok=True)
    return dict(counts)
