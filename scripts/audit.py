"""Read existing GWAS inputs, logs or association output and print JSON."""
import argparse
import csv
from collections import Counter, deque
import json
import math
from pathlib import Path
import re

if __package__:
    from .diagnose import ISSUE, diagnostic_hints
    from .gwas import inspect
    from .probability import adjusted_p, json_p, parse_p, threshold_p
else:
    from diagnose import ISSUE, diagnostic_hints
    from gwas import inspect
    from probability import adjusted_p, json_p, parse_p, threshold_p


def note_carriage_returns(stream, path, warnings):
    endings = stream.newlines
    if isinstance(endings, str):
        endings = (endings,)
    if warnings is not None and endings and any("\r" in ending for ending in endings):
        warnings.append({"code": "carriage_return", "path": str(path),
                         "message": "CRLF or CR line endings detected; use LF for Linux tools."})


def sample_table(path, fields, warnings=None):
    rows = {}
    with Path(path).open(encoding="utf-8-sig") as stream:
        header = stream.readline().split()
        header = [field.lstrip("#") for field in header]
        if len(header) != len(set(header)):
            raise ValueError(f"{path}: duplicate column names")
        indices = [header.index(field) for field in ["FID", "IID", *fields]]
        for line_no, line in enumerate(stream, 2):
            parts = line.split()
            if not parts:
                continue
            if len(parts) != len(header):
                raise ValueError(f"{path}:{line_no}: invalid column count")
            fid, iid, *values = (parts[index] for index in indices)
            if (fid, iid) in rows:
                raise ValueError(f"{path}:{line_no}: duplicate FID/IID")
            rows[fid, iid] = values
        note_carriage_returns(stream, path, warnings)
    return rows


def dependent_covariates(covars, keys, columns):
    """Find columns dependent on the intercept or earlier covariates."""
    basis, dependent = [], []
    for index, name in enumerate(columns):
        vector = [float(covars[key][index]) for key in keys]
        scale = max(map(abs, vector))
        if scale:
            vector = [value / scale for value in vector]
        mean = math.fsum(vector) / len(vector)
        vector = [value - mean for value in vector]
        length = math.sqrt(math.fsum(value * value for value in vector))
        if not length:
            dependent.append(name)
            continue
        residual = [value / length for value in vector]
        for axis in basis:
            projection = math.fsum(a * b for a, b in zip(residual, axis))
            residual = [a - projection * b for a, b in zip(residual, axis)]
        length = math.sqrt(math.fsum(value * value for value in residual))
        if length <= 1e-10:
            dependent.append(name)
        else:
            basis.append([value / length for value in residual])
    return dependent


def inputs(args):
    samples, variants = inspect(args.bfile)
    warnings = []
    fam = Path(args.bfile + ".fam")
    with fam.open() as stream:
        ids = {tuple(row.split()[:2]) for row in stream}
        note_carriage_returns(stream, fam, warnings)
    phenotypes = sample_table(args.pheno, [args.trait], warnings)
    matched = ids.intersection(phenotypes)
    one = getattr(args, "one", False)
    if one and args.model != "logistic":
        raise ValueError("--one requires --model logistic")
    control, case = (0, 1) if one else (1, 2)
    eligible = set()
    for key in matched:
        token = phenotypes[key][0]
        if token.upper() in {"NA", "NAN", ".", "-9"} or (args.model == "logistic" and not one and token == "0"):
            continue
        value = float(token)
        if not math.isfinite(value) or (args.model == "logistic" and value not in (control, case)):
            raise ValueError("Invalid phenotype value for selected model")
        eligible.add(key)
    report = dict(samples=samples, variants=variants, matched=len(matched),
                  missing_in_pheno=len(ids-matched), extra_in_pheno=len(phenotypes.keys()-ids),
                  missing_trait=len(matched-eligible), warnings=warnings)
    dependent = []
    if args.covar:
        covars = sample_table(args.covar, args.covar_cols, warnings)
        eligible = {key for key in eligible.intersection(covars)
                    if all(value.upper() not in {"NA", "NAN", ".", "-9"} and
                           math.isfinite(float(value)) for value in covars[key])}
        if eligible:
            dependent = dependent_covariates(covars, sorted(eligible), args.covar_cols)
    report["dependent_covariates"] = dependent
    report["complete_samples"] = len(eligible)
    values = Counter(float(phenotypes[key][0]) for key in eligible)
    if args.model == "logistic":
        report.update(controls=values[control], cases=values[case], both_classes=len(values) == 2)
    else:
        report["trait_varies"] = len(values) > 1
    reasons = []
    if not eligible:
        reasons.append("No complete matched samples")
    elif args.model == "logistic" and not report["both_classes"]:
        reasons.append("Only one phenotype class remains")
    elif args.model == "linear" and not report["trait_varies"]:
        reasons.append("Quantitative phenotype does not vary")
    if eligible and len(eligible) <= len(args.covar_cols or []) + 2:
        reasons.append("Too few samples for intercept, SNP and selected covariates")
    if dependent:
        reasons.append("Dependent or constant covariates: " + ", ".join(dependent))
    return dict(report, ready_for_association=not reasons, readiness_reasons=reasons)


def logs(args):
    files = []
    for path in args.files:
        tail = deque(maxlen=8)
        issues = {"error": [], "warning": []}
        omitted = {"error": 0, "warning": 0}
        commands = []
        with path.open(encoding="utf-8-sig", errors="replace") as stream:
            for number, line in enumerate(stream, 1):
                item = dict(line=number, text=line.rstrip())
                tail.append(item)
                if ISSUE.search(line):
                    level = "warning" if re.search(r"\bwarning\s*:", line, re.I) else "error"
                    if len(issues[level]) < 30:
                        issues[level].append(dict(item, level=level, checks=diagnostic_hints(line)))
                    else:
                        omitted[level] += 1
                if re.match(r"\s*(?:\+\s*)?(?:\S*/)?plink(?:2)?(?:\.exe)?\s", line, re.I):
                    if len(commands) < 20:
                        commands.append(item)
        evidence = sorted(issues["error"] + issues["warning"], key=lambda item: item["line"])
        files.append(dict(path=str(path.resolve()), evidence=evidence, omitted=omitted,
                          command_lines=commands, tail=list(tail)))
    return dict(files=files)


def chi_square_1df(probability):
    """Invert the one-df chi-square survival function."""
    if probability == 0:
        return None
    if probability == 1:
        return 0.0
    target = float(probability.ln())
    low, high = 0., max(1., math.sqrt(-target))
    for _ in range(64):
        middle = (low + high) / 2
        tail = math.erfc(middle)
        if middle < 26:
            log_tail = math.log(tail)
        else:
            # Asymptotic erfc expansion in log space avoids floating-point underflow.
            t = 1 / (2 * middle * middle)
            log_tail = (-middle * middle - math.log(middle) - .5 * math.log(math.pi)
                        + math.log1p(-t + 3*t*t - 15*t*t*t))
        if log_tail > target:
            low = middle
        else:
            high = middle
    return 2 * ((low + high) / 2) ** 2


def results(args):
    total = valid = hits = 0
    best = None
    best_p = None
    probabilities = []
    zero_p = 0
    threshold = threshold_p(args.threshold if args.threshold is not None else "5e-8")
    threshold_source = "user" if args.threshold is not None else "human_teaching_default"
    adjustable = [] if getattr(args, "adjust_out", None) else None
    with args.file.open(encoding="utf-8-sig") as stream:
        header = stream.readline().split()
        test, p = header.index("TEST"), header.index("P")
        for number, line in enumerate(stream, 2):
            row = line.split()
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"Invalid association row at line {number}")
            if row[test] != "ADD":
                continue
            total += 1
            try:
                value = parse_p(row[p])
            except ValueError as error:
                raise ValueError(f"Line {number}: {error}") from error
            if value is None:
                continue
            zero_p += value == 0
            valid += 1
            probabilities.append(value)
            if adjustable is not None:
                adjustable.append((value, number, row))
            hits += value < threshold
            if best_p is None or value < best_p:
                best_p = value
                best = dict(zip(header, row))
                best.update(P=json_p(value), P_raw=row[p], P_reported_zero=value == 0)
    if adjustable:
        adjusted = adjusted_p([value for value, _, _ in adjustable])
        with args.adjust_out.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(["input_line", *header, "P_BONFERRONI", "P_BH"])
            for (_, number, row), (bonferroni, bh) in zip(adjustable, adjusted):
                writer.writerow([number, *row, bonferroni, bh])
    lambda_gc = None
    if probabilities:
        # The inverse survival function is monotone, so only the central
        # order statistics need transformation. Average on the chi-square scale.
        probabilities.sort()
        lower = chi_square_1df(probabilities[(valid - 1) // 2])
        upper = chi_square_1df(probabilities[valid // 2])
        if lower is not None and upper is not None:
            lambda_gc = (lower + upper) / (2 * .4549)
    status = "unavailable"
    if lambda_gc is not None:
        status = "inflated" if lambda_gc > 1.05 else "deflated" if lambda_gc < .95 else "normal"
    return dict(add_tests=total, valid_tests=valid, missing_tests=total-valid,
                threshold=json_p(threshold), threshold_source=threshold_source, significant_rows=hits, top_hit=best, reported_zero_p=zero_p,
                has_valid_tests=valid > 0,
                lambda_gc=lambda_gc, lambda_gc_status=status)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    preflight = commands.add_parser("inputs")
    for flag in ("--bfile", "--pheno", "--trait"):
        preflight.add_argument(flag, required=True)
    preflight.add_argument("--model", choices=["linear", "logistic"], required=True)
    preflight.add_argument("--one", action="store_true", help="PLINK --1 coding: 0 control, 1 case")
    preflight.add_argument("--covar")
    preflight.add_argument("--covar-cols", nargs="+")
    preflight.set_defaults(handler=inputs)
    log_parser = commands.add_parser("logs")
    log_parser.add_argument("files", nargs="+", type=Path)
    log_parser.set_defaults(handler=logs)
    result_parser = commands.add_parser("results")
    result_parser.add_argument("file", type=Path)
    result_parser.add_argument("--threshold", help="Project-specific P cutoff (default: 5e-8, human teaching)")
    result_parser.add_argument("--adjust-out", type=Path, help="New TSV for Bonferroni and BH results")
    result_parser.set_defaults(handler=results)
    args = parser.parse_args()
    try:
        if args.command == "inputs" and bool(args.covar) != bool(args.covar_cols):
            raise ValueError("--covar and --covar-cols must be supplied together")
        report = args.handler(args)
        blocked = report.get("ready_for_association") is False or report.get("has_valid_tests") is False
        print(json.dumps(dict(status="blocked" if blocked else "success", **report), allow_nan=False))
        if blocked:
            raise SystemExit(2)
    except (ValueError, OSError) as error:
        print(json.dumps(dict(status="error", error=str(error))))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
