"""Compare leaving out each group with removing equally many random lines."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np


def fit(groups, dosage, trait):
    """Group-adjusted additive regression with an HC1 standard error."""
    carriers = int(np.count_nonzero(dosage > 0))
    ref_carriers = int(np.count_nonzero(dosage < 2))
    dosage = np.asarray(dosage, dtype=float).copy()
    trait = np.asarray(trait, dtype=float).copy()
    levels = np.unique(groups)
    n = len(trait)
    alt = int(dosage.sum())
    result = {"carriers": carriers, "n": n, "alt_count": alt, "ref_count": 2 * n - alt,
              "beta": None, "se": None, "ci95": None, "p": None}
    if n <= len(levels) + 1:
        return dict(result, status="insufficient_n")
    for level in levels:
        mask = groups == level
        dosage[mask] -= dosage[mask].mean()
        trait[mask] -= trait[mask].mean()
    information = dosage @ dosage
    if information <= 0:
        return dict(result, status="no_within_group_variation")
    beta = float(dosage @ trait / information)
    residual = trait - beta * dosage
    score = dosage * residual
    se = math.sqrt(float(score @ score) * n / (n - len(levels) - 1)) / information
    if not math.isfinite(beta) or not math.isfinite(se):
        return dict(result, status="non_finite_fit")
    if se <= 0:
        return dict(result, status="zero_standard_error")
    sparse = min(carriers, ref_carriers) < 2
    return dict(result, status="ok", beta=beta, se=se, sparse_allele_support=sparse,
                ci95=[beta - 1.96 * se, beta + 1.96 * se],
                p=None if sparse else math.erfc(abs(beta / se) / math.sqrt(2)))


def audit(groups, outcome, dosage, draws, seed, families=None):
    valid = np.isfinite(outcome) & np.isfinite(dosage)
    groups, outcome, dosage = groups[valid], outcome[valid], dosage[valid]
    families = families[valid] if families is not None else None
    baseline = fit(groups, dosage, outcome)
    interaction = test_interaction(groups, dosage, outcome, families=families)
    comparisons = {}
    for group in sorted(set(groups)):
        keep = groups != group
        n_keep = int(keep.sum())
        rng = np.random.default_rng(seed)
        random_runs = []
        for _ in range(draws):
            index = rng.choice(len(groups), n_keep, replace=False)
            random_runs.append(fit(groups[index], dosage[index], outcome[index]))
        betas = [run["beta"] for run in random_runs if run["status"] == "ok"]
        comparisons[group] = {
            "left_out": fit(groups[keep], dosage[keep], outcome[keep]),
            "random_effect_range": np.quantile(betas, [0.025, 0.975]).tolist() if betas else None,
            "random_estimable": len(betas),
            "random_runs": random_runs,
        }
        if families is not None:
            comparisons[group]["family_reference"] = family_reference(
                groups, dosage, outcome, families, keep, draws, seed)

    return {"full": baseline, "groups": comparisons, "interaction": interaction}


def family_reference(groups, dosage, outcome, families, keep, draws, seed):
    """Equal-size whole-family deletion, restricted to balanced complete cases."""
    levels, inverse, sizes = np.unique(families, return_inverse=True, return_counts=True)
    if not len(levels) or len(set(sizes)) != 1:
        return {"status": "unequal_family_sizes_after_missingness"}
    selected = set(inverse[keep])
    removed = len(levels) - len(selected)
    if not removed or set(inverse[~keep]).intersection(selected):
        return {"status": "omitted_group_is_not_a_union_of_families"}
    rng = np.random.default_rng(seed)
    results = []
    for _ in range(draws):
        retained = rng.choice(len(levels), len(selected), replace=False)
        mask = np.isin(inverse, retained)
        results.append(fit(groups[mask], dosage[mask], outcome[mask]))
    betas = [row["beta"] for row in results if row["status"] == "ok"]
    return {"status": "ok" if betas else "not_estimable", "random_runs": results,
            "random_estimable": len(betas),
            "random_effect_range": np.quantile(betas, [.025, .975]).tolist() if betas else None}


def family_ids(path, sample_ids):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if not {"sample_id", "family"}.issubset(reader.fieldnames or []):
            raise ValueError("Family CSV needs sample_id and family")
        mapping = {}
        for row in reader:
            key, family = row["sample_id"], row["family"]
            if not key or not family or key in mapping:
                raise ValueError("Missing family or duplicate sample ID")
            mapping[key] = family
    if mapping.keys() != set(sample_ids):
        raise ValueError("Family CSV sample IDs must exactly match the candidate CSV")
    return np.array([mapping[key] for key in sample_ids])


def chi_square_sf(statistic, df):
    # Upper incomplete gamma recurrence for positive integer chi-square df.
    x = statistic / 2
    if x == 0:
        return 1.0
    shape = 0.5 if df % 2 else 1.0
    tail = math.erfc(math.sqrt(x)) if df % 2 else math.exp(-x)
    while shape < df / 2:
        tail += math.exp(shape * math.log(x) - x - math.lgamma(shape + 1))
        shape += 1
    return min(tail, 1.0)


def test_interaction(groups, dosage, outcome, families=None):
    """Test equal SNP slopes across all observed groups with a robust Wald test."""
    estimates = {}
    for group in sorted(set(groups)):
        mask = groups == group
        estimates[group] = fit(groups[mask], dosage[mask], outcome[mask])
    result = {"group_estimates": estimates, "wald": None, "df": None,
              "p": None, "p_holm": None}
    if len(estimates) < 2 or any(item["status"] != "ok" for item in estimates.values()):
        return dict(result, status="not_estimable")
    if families is not None and len(np.unique(families)) < len(families):
        return dict(result, status="family_dependence_unmodeled")
    if any(item["sparse_allele_support"] for item in estimates.values()):
        return dict(result, status="sparse_allele_support")
    n = len(outcome)
    df = len(estimates) - 1
    betas = np.array([item["beta"] for item in estimates.values()])
    # Convert each group's HC1 variance back to HC0, then apply joint HC1.
    variances = np.array([item["se"] ** 2 * (item["n"] - 2) / item["n"]
                          for item in estimates.values()]) * n / (n - 2 * len(estimates))
    differences = betas[1:] - betas[0]
    covariance = np.diag(variances[1:]) + variances[0]
    if not np.isfinite(covariance).all():
        return dict(result, status="unstable_covariance")
    try:
        wald = float(differences @ np.linalg.solve(covariance, differences))
    except np.linalg.LinAlgError:
        return dict(result, status="unstable_covariance")
    if not math.isfinite(wald) or wald < 0:
        return dict(result, status="unstable_covariance")
    return dict(result, status="ok", wald=wald, df=df, p=chi_square_sf(wald, df))


def adjust_interactions(results):
    tested = sorted((item["interaction"] for item in results.values()
                     if item["interaction"]["p"] is not None), key=lambda item: item["p"])
    last = 0.0
    for index, test in enumerate(tested):
        last = min(1.0, max(last, (len(tested) - index) * test["p"]))
        test["p_holm"] = last


def read_input(path, include_ids=False):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        table = csv.DictReader(stream)
        required = {"sample_id", "group", "trait"}
        header = table.fieldnames or []
        loci = [field for field in header if field not in required]
        if not required.issubset(header) or len(header) != len(set(header)) or not loci:
            raise ValueError("CSV needs sample_id, group, trait and unique SNP columns")
        rows = list(table)
    ids = set()
    for line, row in enumerate(rows, 2):
        key = row.get("sample_id")
        if None in row or None in row.values() or not key or key in ids or not row["group"]:
            raise ValueError(f"Invalid row length, sample ID or group on line {line}")
        ids.add(key)
    columns = {field: np.array([float(row[field]) if row[field].strip().upper() not in
                               {"", "NA", ".", "NAN"} else np.nan for row in rows])
               for field in ["trait", *loci]}
    if any(np.isinf(values).any() for values in columns.values()):
        raise ValueError("Infinite values are invalid")
    for locus in loci:
        values = columns[locus]
        if not np.isin(values[np.isfinite(values)], [0, 1, 2]).all():
            raise ValueError(f"{locus} needs allele counts 0, 1, 2 or missing")
    groups = np.array([row["group"] for row in rows], dtype=str)
    if len(set(groups)) < 2:
        raise ValueError("At least two groups are needed")
    result = (groups, columns.pop("trait"), columns)
    return (*result, [row["sample_id"] for row in rows]) if include_ids else result


def simulate(path):
    rng = np.random.default_rng(31)
    groups = np.repeat(["A", "B", "C"], [220, 460, 220])
    active = groups == "B"
    dosage = rng.binomial(2, 0.30, size=(len(groups), 3))
    dosage[~active, 1] = 0
    trait = (0.42 * dosage[:, 0] + 0.65 * dosage[:, 1] +
             0.85 * active * dosage[:, 2] + rng.normal(size=len(groups)))
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["sample_id", "group", "trait", "precision", "allele_loss", "effect_shift"])
        for index, (group, value, counts) in enumerate(zip(groups, trait, dosage), 1):
            writer.writerow([f"line_{index:04d}", group, value, *counts])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", type=Path)
    source.add_argument("--simulate", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=100)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--families", type=Path, help="Optional CSV with sample_id,family")
    args = parser.parse_args()
    if args.draws < 1 or args.seed < 0:
        parser.error("draws must be positive and seed must be nonnegative")
    try:
        if args.simulate:
            simulate(args.simulate)
        groups, outcome, loci, ids = read_input(args.input or args.simulate, include_ids=True)
        families = family_ids(args.families, ids) if args.families else None
        results = {name: audit(groups, outcome, dosage, args.draws, args.seed, families)
                   for name, dosage in loci.items()}
        adjust_interactions(results)
        report = {"status": "success", "draws": args.draws, "seed": args.seed,
                  "numpy": np.__version__, "data_kind": "simulated" if args.simulate else "unspecified",
                  "loci": results}
        with args.out.open("x", encoding="utf-8") as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")
    except (ValueError, OSError, csv.Error) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()

