"""Read and validate PLINK genotype metadata and association tables."""

import heapq
import math
import re
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import Iterator, Protocol, TextIO

DEFAULT_THRESHOLD = 5e-8


def fam_fields(path):
    """Validate IDs without parsing the phenotype, which can be replaced."""
    seen = set()
    with Path(path).open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("\ufeff"):
                raise ValueError(f"{path}: FAM has a BOM; save a copy as UTF-8 without BOM for PLINK")
            fields = line.split()
            if not fields:
                continue
            key = tuple(fields[:2])
            if len(fields) != 6 or key in seen:
                raise ValueError("Invalid FAM row or duplicate FID/IID")
            seen.add(key)
            yield fields


def inspect(prefix: str | Path) -> tuple[int, int]:
    """Validate PLINK BED/BIM/FAM files and return sample and variant counts."""
    for ext in (".bed", ".bim", ".fam"):
        if not Path(str(prefix) + ext).is_file():
            raise ValueError(f"Missing {prefix}{ext}")
    sample_count = sum(1 for _ in fam_fields(str(prefix) + ".fam"))
    bim = Path(str(prefix) + ".bim")
    variants = 0
    variant_ids = set()
    with bim.open(encoding="utf-8-sig") as f:
        for line_no, line in enumerate(f, 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 6:
                raise ValueError(f"{bim}:{line_no}: expected six BIM fields")
            try:
                distance = float(fields[2])
            except ValueError:
                raise ValueError(f"{bim}:{line_no}: invalid genetic distance") from None
            if not math.isfinite(distance):
                raise ValueError(f"{bim}:{line_no}: invalid genetic distance")
            if not re.fullmatch(r"[+-]?[0-9]+", fields[3]):
                raise ValueError(f"{bim}:{line_no}: invalid base-pair coordinate")
            variant_id = fields[1]
            if variant_id in variant_ids:
                raise ValueError(f"{bim}:{line_no}: duplicate variant ID {variant_id!r}")
            variant_ids.add(variant_id)
            variants += 1
    bed = Path(str(prefix) + ".bed")
    with bed.open("rb") as f:
        if f.read(3) != bytes([108, 27, 1]):
            raise ValueError("Expected SNP-major PLINK BED")
    if not sample_count or not variants or bed.stat().st_size != 3 + ((sample_count+3)//4)*variants:
        raise ValueError("Empty or inconsistent genotype files")
    return sample_count, variants


class AssociationHeader(list[str]):
    """Store normalized column names and identify the source association format."""

    source_format = "plink"


def association_header(stream: TextIO) -> AssociationHeader:
    """Read the header and normalize native GEMMA Wald column names."""
    header = AssociationHeader(stream.readline().split())
    if len(header) != len(set(header)):
        raise ValueError("Duplicate association column names")
    if {"chr", "rs", "ps", "p_wald"}.issubset(header):
        mapping = {"chr": "CHR", "rs": "SNP", "ps": "BP", "p_wald": "P",
                   "beta": "BETA", "se": "SE", "allele1": "A1", "allele0": "A0"}
        header = AssociationHeader([mapping.get(field, field) for field in header] + ["TEST"])
        header.source_format = "gemma_wald"
        if len(set(header)) != len(header):
            raise ValueError("Ambiguous GEMMA association columns")
    if not {"TEST", "P"}.issubset(header):
        raise ValueError("Association table needs TEST and P columns")
    return header


class _SeenRecords(Protocol):
    def __contains__(self, key: tuple[str, ...]) -> bool: ...
    def __getitem__(self, key: tuple[str, ...]) -> int: ...
    def __setitem__(self, key: tuple[str, ...], line: int) -> None: ...


def additive_records(
    stream: TextIO,
    header: list[str],
    exact: bool = False,
    seen: _SeenRecords | None = None,
) -> Iterator[tuple[dict[str, str], Decimal | float | None]]:
    """Yield validated ADD rows and P values, retaining missing tests as None."""
    if seen is None:
        seen = {}
    identity = [field for field in ("CHR", "BP", "SNP", "TEST") if field in header]
    for number, line in enumerate(stream, 2):
        fields = line.split()
        if not fields:
            continue
        if getattr(header, "source_format", "plink") == "gemma_wald":
            fields.append("ADD")
        if len(fields) != len(header):
            raise ValueError(f"Invalid association row at line {number}")
        row = dict(zip(header, fields))
        if row["TEST"] != "ADD":
            continue
        if "BP" in row:
            try:
                bp = int(row["BP"])
            except ValueError:
                raise ValueError(f"Invalid BP at line {number}") from None
            if bp < 0:
                raise ValueError(f"Invalid BP at line {number}")
        if "SNP" in row or {"CHR", "BP"}.issubset(header):
            key = tuple(str(bp) if field == "BP" else row[field] for field in identity)
            if key in seen:
                raise ValueError(f"Duplicate association record at line {number}; "
                                 f"first occurrence at line {seen[key]}")
            seen[key] = number
        if row["P"].upper() in {"NA", "NAN", "."}:
            yield row, None
            continue
        try:
            value = Decimal(row["P"])
        except InvalidOperation:
            raise ValueError(f"Invalid P value at line {number}") from None
        if not value.is_finite() or not 0 <= value <= 1:
            raise ValueError(f"Invalid P value at line {number}")
        if getattr(header, "source_format", "plink") == "gemma_wald":
            for field in ("BETA", "SE"):
                if field in row:
                    try:
                        estimate = float(row[field])
                    except ValueError:
                        raise ValueError(f"Invalid GEMMA {field} at line {number}") from None
                    if not math.isfinite(estimate) or (field == "SE" and estimate <= 0):
                        raise ValueError(f"Invalid GEMMA {field}")
        yield row, value if exact else float(value)


def summarize_association(
    path: Path, threshold: float | Decimal
) -> tuple[AssociationHeader, list[list[str]], int]:
    """Return normalized columns, the 20 smallest P-value rows and the hit count."""
    hits = 0
    with path.open(encoding="utf-8-sig") as stream:
        header = association_header(stream)

        def additive_rows():
            nonlocal hits
            for row, value in additive_records(stream, header, exact=True):
                if value is None:
                    continue
                hits += value < Decimal(str(threshold))
                yield value, [row[field] for field in header]

        ranked = [row for _, row in heapq.nsmallest(20, additive_rows(), key=lambda item: item[0])]
    if not ranked:
        raise ValueError("No valid additive tests; inspect phenotype and association.log")
    return header, ranked, hits
