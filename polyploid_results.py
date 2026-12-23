"""Validate full GWASpoly output before publishing any association rows."""
import csv
import math
from decimal import Decimal, localcontext
from pathlib import Path
from typing import Any

from dosage_io import NUMBER, table
from dosage_preflight import Study


def score_to_p(token: str) -> str:
    if not NUMBER.fullmatch(token):
        raise ValueError("Invalid -log10(P)")
    score = Decimal(token)
    if not 0 <= score <= 999999999:
        raise ValueError("Invalid or unsupported -log10(P)")
    with localcontext() as ctx:
        ctx.prec = 34
        ctx.Emin = -999999999
        return format(Decimal(10) ** (-score), "E")


def publish(out: Path, study: Study, report: dict[str, Any]) -> None:
    header, rows = table(out/"scores.tsv")
    n = len(study.samples)
    if header != ["marker", "score", "beta", "n"] or len(rows) != len(study.markers):
        raise ValueError("Incomplete GWASpoly output")
    by_id = {row[0]: row[1:] for row in rows}
    failures = {}
    results = []
    for i, marker in enumerate(study.markers, 1):
        key = f"m{i}"
        if key not in by_id:
            raise ValueError(f"Missing marker {key}")
        score, beta, count = by_id[key]
        if count != str(n):
            raise ValueError("Backend sample count changed")
        if any(v in {"NA", "NaN", "Inf", "-Inf"} for v in (score, beta)):
            failures[marker.snp] = f"Non-estimable score={score}, beta={beta}"
            p = beta = "NA"
        else:
            p = score_to_p(score)
            if not NUMBER.fullmatch(beta) or not math.isfinite(float(beta)):
                raise ValueError("Invalid backend effect")
        results.append([marker.chrom, marker.bp, marker.snp, p, "ADD", marker.ref, marker.alt, beta, n])
    report.update(n_after_kinship=n, failed_markers=failures, failed_tests=len(failures),
                  valid_tests=len(results)-len(failures))
    temp = out/"association.tmp"
    with temp.open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writerow("CHR BP SNP P TEST REF ALT BETA N".split())
        writer.writerows(results)
    temp.rename(out/"association.tsv")
