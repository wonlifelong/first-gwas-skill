"""Read existing GWAS inputs, logs or association output and print JSON."""
import argparse
import csv
from collections import Counter, deque
import json
import math
from pathlib import Path
import re

from diagnose import RULES
from gwas import inspect


def sample_table(path, fields):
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
    return rows


def inputs(args):
    samples, variants = inspect(args.bfile)
    with Path(args.bfile + ".fam").open() as stream:
        ids = {tuple(row.split()[:2]) for row in stream}
    phenotypes = sample_table(args.pheno, [args.trait])
    matched = ids.intersection(phenotypes)
    eligible = set()
    for key in matched:
        token = phenotypes[key][0]
        if token.upper() in {"NA", "NAN", ".", "-9"} or (args.model == "logistic" and token == "0"):
            continue
        value = float(token)
        if not math.isfinite(value) or (args.model == "logistic" and value not in (1, 2)):
            raise ValueError("Invalid phenotype value for selected model")
        eligible.add(key)
    report = dict(samples=samples, variants=variants, matched=len(matched),
                  missing_in_pheno=len(ids-matched), extra_in_pheno=len(phenotypes.keys()-ids),
                  missing_trait=len(matched-eligible))
    if args.covar:
        covars = sample_table(args.covar, args.covar_cols)
        eligible = {key for key in eligible.intersection(covars)
                    if all(value.upper() not in {"NA", "NAN", ".", "-9"} and
                           math.isfinite(float(value)) for value in covars[key])}
    report["complete_samples"] = len(eligible)
    values = Counter(float(phenotypes[key][0]) for key in eligible)
    if args.model == "logistic":
        report.update(controls=values[1], cases=values[2], both_classes=len(values) == 2)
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
    return dict(report, ready_for_association=not reasons, readiness_reasons=reasons)


def logs(args):
    files = []
    for path in args.files:
        tail = deque(maxlen=8)
        issues = []
        commands = []
        with path.open(encoding="utf-8-sig", errors="replace") as stream:
            for number, line in enumerate(stream, 1):
                item = dict(line=number, text=line.rstrip())
                tail.append(item)
                if re.search(r"\b(error|fatal|killed|failed|cancelled|timeout|oom|warning)\b|out of memory", line, re.I):
                    if len(issues) < 30:
                        issues.append(dict(item, checks=[hint for pattern, hint in RULES
                                                       if re.search(pattern, line, re.I)]))
                if re.match(r"\s*(?:\+\s*)?(?:\S*/)?plink(?:2)?(?:\.exe)?\s", line, re.I):
                    if len(commands) < 20:
                        commands.append(item)
        files.append(dict(path=str(path.resolve()), evidence=issues, command_lines=commands, tail=list(tail)))
    return dict(files=files)


def results(args):
    total = valid = hits = 0
    best = None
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
            if row[p].upper() in {"NA", "NAN", "."}:
                continue
            value = float(row[p])
            if not 0 <= value <= 1:
                raise ValueError(f"Invalid P value at line {number}")
            valid += 1
            if adjustable is not None:
                adjustable.append((value, number, row))
            hits += value < args.threshold
            if best is None or value < best["P"]:
                best = dict(zip(header, row))
                best["P"] = value
    if adjustable:
        adjusted = {}
        tail = 1.
        for rank, (value, number, _) in enumerate(sorted(adjustable, reverse=True), 1):
            tail = min(tail, value * valid / (valid - rank + 1))
            adjusted[number] = tail
        with args.adjust_out.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(["input_line", *header, "P_BONFERRONI", "P_BH"])
            for value, number, row in adjustable:
                writer.writerow([number, *row, min(1., value * valid), adjusted[number]])
    return dict(add_tests=total, valid_tests=valid, missing_tests=total-valid,
                threshold=args.threshold, significant_rows=hits, top_hit=best,
                has_valid_tests=valid > 0)


def main():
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
    result_parser.add_argument("--threshold", type=float, default=5e-8)
    result_parser.add_argument("--adjust-out", type=Path, help="New TSV for Bonferroni and BH results")
    result_parser.set_defaults(handler=results)
    args = parser.parse_args()
    try:
        if args.command == "inputs" and bool(args.covar) != bool(args.covar_cols):
            raise ValueError("--covar and --covar-cols must be supplied together")
        if args.command == "results" and not 0 < args.threshold <= 1:
            raise ValueError("--threshold must be in (0, 1]")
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
