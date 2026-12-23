"""Strict biallelic ALT-copy dosage input."""
import math
import re
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

META = ["CHR", "BP", "SNP", "REF", "ALT"]
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?")


@dataclass(frozen=True)
class Marker:
    chrom: str
    bp: int
    snp: str
    ref: str
    alt: str
    values: tuple[float | None, ...]


def table(path: Path) -> tuple[list[str], list[list[str]]]:
    with Path(path).open(encoding="utf-8-sig") as stream:
        rows = [line.rstrip("\n").split("\t") for line in stream]
    if len(rows) < 2:
        raise ValueError(f"{path}: header and data required")
    header = rows[0]
    if len(header) != len(set(header)):
        raise ValueError(f"{path}: duplicate column or sample ID")
    for line, row in enumerate(rows, 1):
        if len(row) != len(header) or any(not v or re.search(r"[\s\x00]", v) for v in row):
            raise ValueError(f"{path}:{line}: invalid width, empty or whitespace-containing field")
    return header, rows[1:]


def read_dosage(path: Path, ploidy: int, dosage_kind: str) -> tuple[list[str], list[Marker]]:
    if type(ploidy) is not int or ploidy < 2 or dosage_kind not in ("hard", "expected"):
        raise ValueError("Explicit integer ploidy >= 2 and hard or expected dosage required")
    header, rows = table(path)
    if header[:5] != META or len(header) <= 5:
        raise ValueError("Expected CHR BP SNP REF ALT and sample columns in dosage TSV, not BED")
    seen = set()
    refs = {}
    markers = []
    for chrom, bp, snp, ref, alt, *tokens in rows:
        if chrom.upper() in {"NA", ".", "0", "NAN", "INF"} or chrom.startswith("-") or not re.fullmatch("[1-9][0-9]*", bp):
            raise ValueError(f"{snp}: invalid chromosome or BP")
        if snp in seen or snp in {".", "NA"}:
            raise ValueError(f"Duplicate or missing SNP: {snp}")
        seen.add(snp)
        ref, alt = ref.upper(), alt.upper()
        if not re.fullmatch("[ACGT]+", ref) or not re.fullmatch("[ACGT]+", alt) or ref == alt:
            raise ValueError(f"{snp}: invalid biallelic REF/ALT")
        if refs.setdefault((chrom, bp), ref) != ref:
            raise ValueError(f"{snp}: conflicting reference allele")
        values = []
        for sample, token in zip(header[5:], tokens):
            if token == "NA":
                values.append(None)
                continue
            if not NUMBER.fullmatch(token) or not math.isfinite(float(token)):
                raise ValueError(f"{snp}/{sample}: invalid dosage {token}")
            value = Decimal(token)
            if not 0 <= value <= ploidy or (dosage_kind == "hard" and value != value.to_integral_value()):
                raise ValueError(f"{snp}/{sample}: invalid {dosage_kind} dosage {token}")
            if value and not float(value):
                raise ValueError(f"{snp}/{sample}: dosage underflow")
            values.append(float(value))
        markers.append(Marker(chrom, int(bp), snp, ref, alt, tuple(values)))
    return header[5:], markers


def numeric_table(path: Path, fields: tuple[str, ...]) -> dict[str, list[float]]:
    header, rows = table(path)
    if "sample_id" not in header or "sample_id" in fields or len(set(fields)) != len(fields):
        raise ValueError("Expected sample_id and distinct numeric columns")
    indices = [header.index(name) for name in fields]
    result = {}
    for row in rows:
        key = row[header.index("sample_id")]
        if key in result:
            raise ValueError(f"Duplicate sample_id: {key}")
        tokens = [row[i] for i in indices]
        if any(not NUMBER.fullmatch(v) or not math.isfinite(float(v)) for v in tokens):
            raise ValueError(f"{path}: finite numeric observations required for {key}")
        result[key] = list(map(float, tokens))
    return result
