"""Opt-in measurement and genotype call preflight for quantitative traits."""

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median, stdev

import numpy as np


def read_table(path, required):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or not set(required) <= set(header):
            raise ValueError(f"{path}: duplicate headers or missing required fields {required}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: wrong field count")
            yield reader.line_num, row


def number(token):
    if token.strip().upper() in {"", ".", "NA", "NAN"}:
        return None
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite value {token}")
    return value


def sample(row):
    key = (row["FID"], row["IID"])
    if any(not value or any(char.isspace() for char in value) for value in key):
        raise ValueError("FID and IID must be nonempty and contain no whitespace")
    return key


def summary(values):
    valid = [value for value in values if value is not None]
    return dict(n=len(values), observed=len(valid),
                missing_fraction=1 - len(valid) / len(values),
                median=median(valid) if valid else None,
                sd=stdev(valid) if len(valid) > 1 else None)


def flag_outliers(records):
    groups = defaultdict(list)
    for record in records:
        if record["value"] is not None:
            groups[record["stratum"]].append(record)
    for group in groups.values():
        values = [record["value"] for record in group]
        center = median(values)
        mad = median(abs(value - center) for value in values)
        if len(values) >= 5 and mad > 0:
            for record in group:
                record["outlier"] = abs(record["value"] - center) > 3.5 * 1.4826 * mad


def adjusted_means(observations, factors):
    # Full genotype indicators and treatment-coded nuisance factors.
    keys = sorted({key for key, _, _ in observations})
    key_index = {key: index for index, key in enumerate(keys)}
    levels = [sorted({row[factor] for _, _, row in observations}) for factor in factors]
    design = np.array([
        [float(index == key_index[key]) for index in range(len(keys))]
        + [float(row[factor] == level) for factor, categories in zip(factors, levels)
           for level in categories[1:]]
        for key, _, row in observations
    ])
    y = np.array([value for _, value, _ in observations])
    beta, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
    df = len(y) - rank
    if rank != design.shape[1] or df <= 0:
        raise ValueError("Adjusted means require a connected, full-rank design and residual degrees of freedom")
    inverse = np.linalg.pinv(design)
    variance = np.sum((y - design @ beta) ** 2) / df
    contrasts = np.column_stack((np.eye(len(keys)), np.tile(
        design[:, len(keys):].mean(axis=0), (len(keys), 1))))
    return {key: (float(value), float(se)) for key, value, se in zip(
        keys, contrasts @ beta, np.sqrt(variance * np.sum((contrasts @ inverse) ** 2, axis=1)))}


def phenotype(args):
    factors = [field for field in (args.environment, args.batch) if field]
    fields = [field for field in (args.unit, args.repeat_type, args.origin) if field]
    records, by_unit, by_type = [], defaultdict(list), defaultdict(list)
    batch_origin, units = Counter(), defaultdict(list)
    raw_count, metadata = Counter(), defaultdict(lambda: defaultdict(set))
    for line, row in read_table(args.pheno, ["FID", "IID", args.trait, *fields, *factors]):
        key, value = sample(row), number(row[args.trait])
        unit = row[args.unit] if args.unit else ""
        kind = row[args.repeat_type].lower() if args.repeat_type else "unspecified"
        if kind not in {"technical", "biological", "unspecified", ""}:
            raise ValueError(f"Line {line}: repeat type must be technical or biological")
        if kind == "technical" and not unit:
            raise ValueError(f"Line {line}: technical repeats require an analysis unit")
        if not all(row[field] for field in factors):
            raise ValueError(f"Line {line}: missing environment or batch level")
        unit_key = (*key, *(row[field] for field in factors), unit)
        by_unit[unit_key].append(value)
        by_type[unit_key, kind or "unspecified"].append(value)
        if args.batch and args.origin:
            batch_origin[row[args.batch], row[args.origin]] += 1
        for field in (args.batch, args.origin):
            if field and row[field]:
                metadata[key][field].add(row[field])
        records.append(dict(line=line, key=key, value=value, outlier=False, stratum=unit_key[:-1], raw=row))
        if value is not None:
            raw_count[key] += 1
            units[(unit_key, None if kind == "technical" else line)].append((key, value, row))
    flag_outliers(records)
    observations = [(rows[0][0], sum(row[1] for row in rows) / len(rows), rows[0][2])
                    for rows in units.values()]
    groups = defaultdict(list)
    for key, value, _ in observations:
        groups[key].append(value)
    if not groups:
        raise ValueError("No finite phenotype observations")
    counts = {len(values) for values in groups.values()}
    varying_factors = [field for field in factors if len({row[field] for _, _, row in observations}) > 1]
    adjusted = args.method == "adjusted" or (
        args.method == "auto" and (varying_factors or len(counts) > 1))
    estimation_error = None
    if adjusted:
        try:
            estimates = adjusted_means(observations, varying_factors)
        except ValueError as exc:
            estimates, estimation_error = {}, str(exc)
    else:
        estimates = {
            key: (sum(values) / len(values), stdev(values) / math.sqrt(len(values))
                  if len(values) > 1 else None) for key, values in groups.items()
        }
    cells = [(batch, origin) for batch, origin in batch_origin if batch and origin]
    batches, origins = {batch for batch, _ in cells}, {origin for _, origin in cells}
    batch_origin_rank = None
    if batches and origins:
        matrix = [[float(batch == x) for x in sorted(batches)]
                  + [float(origin == x) for x in sorted(origins)] for batch, origin in cells]
        batch_origin_rank = int(np.linalg.matrix_rank(matrix))
    effects = [dict(FID=key[0], IID=key[1], estimate=estimates[key][0] if key in estimates else None,
                    se=estimates[key][1] if key in estimates else None, n=len(groups.get(key, [])),
                    raw_n=raw_count[key]) for key in sorted({record["key"] for record in records})]
    return dict(records=records, unit_factors=factors,
                units=[dict(key=key, **summary(values)) for key, values in by_unit.items()],
                repeat_types=[dict(key=key, type=kind, **summary(values))
                              for (key, kind), values in by_type.items()],
                batch_origin=[dict(batch=batch, origin=origin, n=n)
                              for (batch, origin), n in sorted(batch_origin.items())],
                batch_origin_aliased=(batch_origin_rank < len(batches) + len(origins) - 1
                                      if batch_origin_rank is not None else None),
                effects=effects, estimation_error=estimation_error, estimate_type="fixed_effect_adjusted_mean" if adjusted else "mean",
                precision_warning="PLINK and this GEMMA workflow treat estimates as unweighted. "
                                  "SE and between-estimate covariance are not propagated."), metadata


def genotype(args, phenotype_report, metadata):
    required = ["FID", "IID", "variant", "dosage"]
    effects = {(row["FID"], row["IID"]): row["estimate"] for row in phenotype_report["effects"]}
    strata, variants, seen = defaultdict(list), defaultdict(list), set()
    for line, row in read_table(args.calls, required):
        key, variant = sample(row), row["variant"]
        identity = (*key, variant)
        if not variant or identity in seen:
            raise ValueError(f"Calls line {line}: empty variant or duplicate sample/variant")
        seen.add(identity)
        dosage, dp, gq, confidence = [number(row.get(field, "")) for field in
                                      ("dosage", "DP", "GQ", "confidence")]
        if dosage is not None and (not dosage.is_integer() or not 0 <= dosage <= args.ploidy):
            raise ValueError(f"Calls line {line}: expected hard-call dosage 0..{args.ploidy}")
        if any(value is not None and value < 0 for value in (dp, gq, confidence)) or (
                confidence is not None and confidence > 1):
            raise ValueError(f"Calls line {line}: invalid quality field")
        call = (dosage, dp, gq, confidence)
        variants[variant].append(call)
        for label, field in (("batch", args.batch), ("origin", args.origin)):
            if field or label in row:
                values = {row[label]} if row.get(label) else metadata[key][field]
                level = next(iter(values)) if len(values) == 1 else (
                    "<multiple>" if values else "<missing>")
                strata[label, level].append(call)
        value = effects.get(key)
        index = sum(value >= cut for cut in args.trait_cut) if value is not None else None
        strata["phenotype_interval", str(index) if index is not None else "<missing>"].append(call)
    if not variants:
        raise ValueError(f"{args.calls}: no genotype call records (expected at least one data row)")
    report = dict(ploidy=args.ploidy, phenotype_cuts=args.trait_cut,
                  quality_grouping="Calls use optional batch/origin columns, then phenotype metadata.",
                  thresholds=dict(DP=args.min_dp, GQ=args.min_gq, confidence=args.min_confidence),
                  variants={key: call_summary(args, calls) for key, calls in variants.items()},
                  strata=[dict(field=field, level=level, **call_summary(args, calls))
                          for (field, level), calls in sorted(strata.items())])
    if not any(variant["dosage"]["observed"] for variant in report["variants"].values()):
        report["quality_warning"] = ("No valid hard calls: all dosages are missing. "
                                     "Genotype quality could not be evaluated.")
    return report


def call_summary(args, calls):
    result = {name: summary(list(values)) for name, values in
              zip(("dosage", "DP", "GQ", "confidence"), zip(*calls))}
    dosages = Counter(call[0] for call in calls)
    result["dosage_counts"] = {i: dosages[i] for i in range(args.ploidy + 1)}
    for index, name, threshold in ((1, "DP", args.min_dp), (2, "GQ", args.min_gq),
                                   (3, "confidence", args.min_confidence)):
        known = [call[index] for call in calls if call[0] is not None and call[index] is not None]
        result[name]["evaluated_called"] = len(known)
        result[name]["low_fraction"] = (sum(value < threshold for value in known) / len(known)
                                        if known else None)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pheno", type=Path, required=True)
    parser.add_argument("--trait", required=True)
    for field in ("unit", "repeat-type", "environment", "batch", "origin"):
        parser.add_argument("--" + field)
    parser.add_argument("--method", choices=("auto", "mean", "adjusted"), default="auto")
    parser.add_argument("--calls", type=Path)
    parser.add_argument("--ploidy", type=int, default=2)
    parser.add_argument("--trait-cut", type=float, action="append", default=[])
    parser.add_argument("--min-dp", type=float, default=8)
    parser.add_argument("--min-gq", type=float, default=20)
    parser.add_argument("--min-confidence", type=float, default=.9)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if (args.ploidy < 1 or not all(math.isfinite(x) for x in
            [args.min_dp, args.min_gq, args.min_confidence, *args.trait_cut])
            or min(args.min_dp, args.min_gq) < 0 or not 0 <= args.min_confidence <= 1
            or sorted(set(args.trait_cut)) != args.trait_cut):
        parser.error("Invalid ploidy, thresholds or phenotype cutpoints")
    try:
        report, metadata = phenotype(args)
        if args.calls:
            report["genotype"] = genotype(args, report, metadata)
            warning = report["genotype"].get("quality_warning")
            if warning:
                print(f"Warning: {args.calls}: {warning}", file=sys.stderr)
        content = json.dumps(report, indent=2, allow_nan=False)
        with args.out.open("x", encoding="utf-8") as stream:
            stream.write(content + "\n")
        if report["estimation_error"]:
            parser.exit(2, report["estimation_error"] + "\n")
    except (OSError, ValueError) as exc:
        parser.exit(2, f"{exc}\n")


if __name__ == "__main__":
    main()
