"""Read existing GWAS inputs, logs or association output and print JSON."""
from decimal import Decimal
import argparse
from collections import Counter
from collections.abc import Iterable, Sequence
import json
import math
from pathlib import Path
from typing import Any

from diagnose import scan_log
from io_utils import DEFAULT_THRESHOLD, additive_records, association_header, fam_fields, inspect
from multiple_testing import adjust
from phenotype import distribution


def sample_table(path: str | Path, fields: Sequence[str]) -> dict[tuple[str, str], list[str]]:
    """Read requested columns keyed by unique FID/IID pairs."""
    rows = {}
    with Path(path).open(encoding="utf-8-sig") as stream:
        first = stream.readline()
        tabular = "\t" in first
        header = [field.strip() for field in first.rstrip("\r\n").split("\t")] if tabular else first.split()
        header = [field.lstrip("#") for field in header]
        if len(header) != len(set(header)):
            raise ValueError(f"{path}: duplicate column names")
        indices = [header.index(field) for field in ["FID", "IID", *fields]]
        for line_no, line in enumerate(stream, 2):
            if not line.strip():
                continue
            parts = [field.strip() for field in line.rstrip("\r\n").split("\t")] if tabular else line.split()
            if len(parts) != len(header):
                raise ValueError(f"{path}:{line_no}: invalid column count")
            fid, iid, *values = (parts[index] for index in indices)
            if not fid or not iid:
                raise ValueError(f"{path}:{line_no}: empty FID/IID")
            if (fid, iid) in rows:
                raise ValueError(f"{path}:{line_no}: duplicate FID/IID")
            rows[fid, iid] = values
    return rows


def numeric_value(token: str, *, allow_plink_minus9: bool = False) -> float | None:
    """Convert a numeric token and map the supported missing markers to None."""
    if token.upper() in {"", "NA", "NAN", "."}:
        return None
    value = float(token)
    return None if allow_plink_minus9 and value == -9 else value


def covariate_values(key, names, tokens):
    values = []
    for name, token in zip(names, tokens):
        value = numeric_value(token)
        if value is not None and not math.isfinite(value):
            raise ValueError(f"Nonfinite covariate {name} for FID/IID {key}")
        values.append(value)
    return values


def dependent_covariates(names: Sequence[str], rows: Iterable[Sequence[float]]) -> list[str]:
    """Check numerical rank with an intercept and unit-scaled covariate columns."""
    basis = [[1 / math.sqrt(len(rows))] * len(rows)]
    dependent = []
    for name, column in zip(names, zip(*rows)):
        # Subtract an anchor before scaling: a large intercept must not erase
        # measurable variation or change the dependence decision.
        vector = [value - column[0] for value in column]
        if not all(math.isfinite(value) for value in vector):
            scale = max(map(abs, column))
            vector = [value / scale - column[0] / scale for value in column]
        scale = max(map(abs, vector))
        if scale == 0:
            dependent.append(name)
            continue
        vector = [value / scale for value in vector]
        mean = math.fsum(vector) / len(vector)
        vector = [value - mean for value in vector]
        original_norm = math.sqrt(math.fsum(value * value for value in vector))
        # Reorthogonalize to reduce accumulated cancellation near dependencies.
        for _ in range(2):
            for direction in basis:
                projection = math.fsum(x * y for x, y in zip(vector, direction))
                vector = [x - projection * y for x, y in zip(vector, direction)]
        norm = math.sqrt(math.fsum(value * value for value in vector))
        if norm <= 1e-10 * original_norm:
            dependent.append(name)
        else:
            basis.append([value / norm for value in vector])
    return dependent


def inputs(args: argparse.Namespace) -> dict[str, Any]:
    """Audit genotype, phenotype and covariate alignment and model suitability."""
    samples, variants = inspect(args.bfile)
    ids = {tuple(fields[:2]) for fields in fam_fields(args.bfile + ".fam")}
    phenotypes = sample_table(args.pheno, [args.trait])
    matched = ids.intersection(phenotypes)
    eligible = set()
    for key in matched:
        value = numeric_value(phenotypes[key][0], allow_plink_minus9=True)
        if value is None or (args.model == "logistic" and value == 0):
            continue
        if not math.isfinite(value) or (args.model == "logistic" and value not in (1, 2)):
            raise ValueError("Invalid phenotype value for selected model")
        eligible.add(key)
    report = dict(samples=samples, variants=variants, matched=len(matched),
                  missing_in_pheno=len(ids-matched), extra_in_pheno=len(phenotypes.keys()-ids),
                  missing_trait=len(matched-eligible))
    if args.covar:
        covars = sample_table(args.covar, args.covar_cols)
        complete_covars = {}
        for key in sorted(covars):
            row = covariate_values(key, args.covar_cols, covars[key])
            if key in eligible and None not in row:
                complete_covars[key] = row
        eligible = complete_covars.keys()
    report["complete_samples"] = len(eligible)
    values = Counter(float(phenotypes[key][0]) for key in eligible)
    if args.model == "logistic":
        report.update(controls=values[1], cases=values[2], both_classes=len(values) == 2)
    else:
        report["trait_varies"] = len(values) > 1
        report["phenotype_distribution"] = distribution(
            [(key, float(phenotypes[key][0])) for key in sorted(eligible)])
        report["phenotype_distribution"]["scope"] = "complete phenotype/covariate samples"
    if not matched:
        report.update(status="error", error="No matching FID/IID pairs between genotype and phenotype")
    elif not eligible:
        report.update(status="error", error="No samples with complete phenotype and covariates")
    elif args.model == "logistic" and not report["both_classes"]:
        report.update(status="error", error="Logistic regression needs both controls (1) and cases (2)")
    elif args.model == "linear" and not report["trait_varies"]:
        report.update(status="error", error="Linear regression needs a phenotype that varies")
    elif args.covar:
        dependent = dependent_covariates(args.covar_cols, complete_covars.values())
        if dependent:
            report.update(status="error", error="Covariates are constant or linearly dependent",
                          dependent_covariates=dependent)
        elif len(eligible) <= len(args.covar_cols) + 2:
            report.update(status="error",
                          error="Too few complete samples for the intercept, SNP and covariates")
    elif len(eligible) <= 2:
        report.update(status="error",
                      error="Too few complete samples for the intercept and SNP")
    return report


def logs(args: argparse.Namespace) -> dict[str, Any]:
    """Collect diagnostic evidence from the requested log files."""
    return dict(files=[
        dict(path=str(path.resolve()), **scan_log(path, evidence_limit=30, command_limit=20))
        for path in args.files
    ])


def results(args: argparse.Namespace) -> dict[str, Any]:
    """Count additive tests and report the strongest association."""
    total = valid = hits = 0
    best = None
    best_value = None
    with args.file.open(encoding="utf-8-sig") as stream:
        header = association_header(stream)
        for row, value in additive_records(stream, header, exact=True):
            total += 1
            if value is None:
                continue
            valid += 1
            hits += value < Decimal(str(args.threshold))
            if best is None or value < best_value:
                best = dict(row)
                best_value = value
                best["P"] = str(value) if value and float(value) == 0 else float(value)
    report = dict(source_format=getattr(header, "source_format", "plink"), add_tests=total, valid_tests=valid, missing_tests=total-valid,
                  threshold=args.threshold, significant_rows=hits if valid else None, top_hit=best)
    if not valid:
        report.update(status="error", error="No valid additive tests")
    return report


def main() -> int:
    """Parse an audit command, print its JSON report and return its exit status."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    preflight = commands.add_parser("inputs")
    for flag in ("--bfile", "--pheno", "--trait"):
        preflight.add_argument(flag, required=True)
    preflight.add_argument("--model", choices=["linear", "logistic"], required=True)
    preflight.add_argument("--covar")
    preflight.add_argument("--covar-cols", nargs="+")
    preflight.set_defaults(handler=inputs)
    log_parser = commands.add_parser("logs")
    log_parser.add_argument("files", nargs="+", type=Path)
    log_parser.set_defaults(handler=logs)
    result_parser = commands.add_parser("results")
    result_parser.add_argument("file", type=Path)
    result_parser.add_argument("--threshold", type=float, default=DEFAULT_THRESHOLD)
    result_parser.add_argument("--adjust-out", type=Path)
    result_parser.add_argument("--alpha", type=float, default=.05)
    result_parser.set_defaults(handler=results)
    args = parser.parse_args()
    try:
        if args.command == "inputs" and bool(args.covar) != bool(args.covar_cols):
            raise ValueError("--covar and --covar-cols must be supplied together")
        if args.command == "results" and not 0 < args.threshold <= 1:
            raise ValueError("--threshold must be in (0, 1]")
        report = {"status": "success", **args.handler(args)}
        if args.command == "results" and args.adjust_out:
            report["multiple_testing"] = adjust(args.file, args.adjust_out, args.alpha)
        print(json.dumps(report, allow_nan=False))
    except (ValueError, OSError) as error:
        print(json.dumps(dict(status="error", error=str(error))))
        raise SystemExit(1)
    return int(report["status"] == "error")


if __name__ == "__main__":
    raise SystemExit(main())
