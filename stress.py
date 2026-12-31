"""Compare leaving out each group with removing equally many random lines."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from io_utils import association_header, additive_records


MIN_INFORMATIVE_CARRIERS = 5
MAX_PARTIAL_LEVERAGE = 0.2


def fit(groups, dosage, trait):
    """Group-adjusted HC1 regression with asymptotic normal inference.

    HC1 is a sandwich variance estimate: n - groups - 1 is the residual
    df used in its scaling, not an exact Student-t reference distribution.
    """
    raw_dosage = dosage
    genotype_counts = [int(np.count_nonzero(dosage == value)) for value in (0, 1, 2)]
    dosage = dosage.astype(float, copy=True)
    trait = trait.astype(float, copy=True)
    levels = np.unique(groups)
    n = len(trait)
    alt = int(dosage.sum())
    ref = 2 * n - alt
    result = {"carriers": n - genotype_counts[0], "n": n, "alt_count": alt,
              "ref_count": ref, "minor_allele_count": min(alt, ref),
              "genotype_counts": genotype_counts, "informative_alt_carriers": 0,
              "informative_ref_carriers": 0, "within_group_dosage_ss": None,
              "max_partial_leverage": None,
              "beta": None, "se": None, "ci95": None, "p": None}
    if n <= len(levels) + 1:
        return dict(result, status="insufficient_n")
    informative = np.zeros(n, dtype=bool)
    for level in levels:
        mask = groups == level
        calls = dosage[mask]
        informative[mask] = calls.min() != calls.max()
        dosage[mask] -= dosage[mask].mean()
        trait[mask] -= trait[mask].mean()
    information = dosage @ dosage
    result["within_group_dosage_ss"] = float(information)
    if information <= 0:
        return dict(result, status="no_within_group_variation")
    beta = float(dosage @ trait / information)
    if not math.isfinite(beta):
        return dict(result, status="non_finite_fit")
    alt_carriers = int(np.count_nonzero(informative & (raw_dosage > 0)))
    ref_carriers = int(np.count_nonzero(informative & (raw_dosage < 2)))
    leverage = float(np.max(dosage ** 2) / information)
    result.update(beta=beta, informative_alt_carriers=alt_carriers,
                  informative_ref_carriers=ref_carriers, max_partial_leverage=leverage)
    if min(alt_carriers, ref_carriers) < MIN_INFORMATIVE_CARRIERS:
        return dict(result, status="insufficient_allele_support")
    if leverage > MAX_PARTIAL_LEVERAGE:
        return dict(result, status="high_partial_leverage")
    residual = trait - beta * dosage
    # Exact fits can leave roundoff-sized residuals after group centering.
    scale = max(np.max(np.abs(trait)), abs(beta) * np.max(np.abs(dosage)))
    if np.max(np.abs(residual)) <= 8 * np.finfo(float).eps * n * scale:
        return dict(result, status="zero_standard_error")
    score = dosage * residual
    se = math.sqrt(float(score @ score) * n / (n - len(levels) - 1)) / information
    if not math.isfinite(beta) or not math.isfinite(se):
        return dict(result, beta=None, status="non_finite_fit")
    if se <= 0:
        return dict(result, status="zero_standard_error")
    return dict(result, status="ok", beta=beta, se=se,
                ci95=[beta - 1.96 * se, beta + 1.96 * se],
                p=math.erfc(abs(beta / se) / math.sqrt(2)))


def audit(groups, outcome, dosage, draws, seed):
    valid = np.isfinite(outcome) & np.isfinite(dosage)
    coverage = {}
    for group in np.unique(groups):
        members = groups == group
        coverage[group] = {
            "input_n": int(members.sum()),
            "complete_n": int((members & valid).sum()),
        }
    missing_groups = [group for group, counts in coverage.items() if not counts["complete_n"]]
    groups, outcome, dosage = groups[valid], outcome[valid], dosage[valid]
    baseline = fit(groups, dosage, outcome)
    interaction = test_interaction(groups, dosage, outcome)
    if missing_groups:
        interaction.update(status="not_estimable", reason="groups_without_complete_samples",
                           missing_groups=missing_groups, wald=None, df=None, p=None)
    comparisons = {}
    levels = sorted(set(groups))
    streams = np.random.SeedSequence(seed).spawn(len(levels))
    for group, stream in zip(levels, streams):
        keep = groups != group
        n_keep = int(keep.sum())
        rng = np.random.default_rng(stream)
        random_runs = []
        for _ in range(draws):
            index = rng.choice(len(groups), n_keep, replace=False)
            random_runs.append(fit(groups[index], dosage[index], outcome[index]))
        betas = [run["beta"] for run in random_runs if run["status"] == "ok"]
        comparisons[group] = {
            "left_out": fit(groups[keep], dosage[keep], outcome[keep]),
            "random_effect_range": np.quantile(betas, [0.025, 0.975]).tolist() if betas else None,
            "random_estimable": len(betas),
            "random_supported_fraction": len(betas) / draws,
            "random_runs": random_runs,
        }
    return {"full": baseline, "group_coverage": coverage,
            "groups": comparisons, "interaction": interaction}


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


def test_interaction(groups, dosage, outcome):
    """Test equal SNP slopes across all observed groups with a robust Wald test."""
    estimates = {}
    for group in sorted(set(groups)):
        mask = groups == group
        estimates[group] = fit(groups[mask], dosage[mask], outcome[mask])
    result = {"group_estimates": estimates, "wald": None, "df": None,
              "p": None, "p_holm": None}
    if len(estimates) < 2 or any(item["status"] != "ok" for item in estimates.values()):
        return dict(result, status="not_estimable")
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


def read_input(path, min_groups=2, *, ploidy=2):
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
        if None in row or None in row.values():
            raise ValueError(f"Invalid row length on line {line}")
        row["sample_id"] = row["sample_id"].strip()
        row["group"] = row["group"].strip()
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
        observed = values[np.isfinite(values)]
        if np.any((observed < 0) | (observed > ploidy) | (observed != np.floor(observed))):
            raise ValueError(f"{locus} needs integer allele counts 0..{ploidy} or missing")
    groups = np.array([row["group"] for row in rows], dtype=str)
    if len(set(groups)) < min_groups:
        raise ValueError(f"At least {min_groups} groups are needed")
    return groups, columns.pop("trait"), columns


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


def association_evidence(path, markers=None):
    """Validate upstream results; summary tables cannot refit kinship models."""
    records = {}
    with path.open(encoding="utf-8-sig") as stream:
        header = association_header(stream)
        if "SNP" not in header:
            raise ValueError("Association evidence needs SNP IDs")
        seen = set()
        for row, p in additive_records(stream, header, exact=True):
            marker = row["SNP"]
            if marker in seen:
                raise ValueError(f"Ambiguous repeated SNP ID: {marker}")
            seen.add(marker)
            if markers is None or marker in markers:
                records[marker] = dict(row, P=(str(p) if p and float(p) == 0 else float(p) if p is not None else None))
    if markers is not None and set(markers)-records.keys():
        raise ValueError("Candidate SNPs missing from association results: " +
                         ", ".join(sorted(set(markers)-records.keys())))
    if not records:
        raise ValueError("No association records")
    return dict(source_format=getattr(header, "source_format", "plink"), records=records,
                interpretation="Upstream evidence only; HC1 sensitivity does not refit LMM "
                "or verify allele orientation, phenotype scale or original covariates")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--input", type=Path)
    source.add_argument("--simulate", type=Path)
    parser.add_argument("--association", type=Path, help="PLINK or GEMMA Wald evidence table")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=100)
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    if not (args.input or args.simulate or args.association):
        parser.error("Supply --input, --simulate or --association")
    if args.draws < 1 or args.seed < 0:
        parser.error("draws must be positive and seed must be nonnegative")
    try:
        source_path = args.input or args.simulate or args.association
        if args.out.resolve() == source_path.resolve():
            raise ValueError("Input CSV and output JSON must use different paths")
        if args.out.exists() or args.out.is_symlink():
            raise FileExistsError(f"Output path already exists: {args.out}")
        if args.association and args.out.resolve() == args.association.resolve():
            raise ValueError("Association input and output must use different paths")
        if args.association and not (args.input or args.simulate):
            evidence = association_evidence(args.association)
            with args.out.open("x", encoding="utf-8") as stream:
                json.dump(dict(status="success", association=evidence), stream, indent=2, allow_nan=False)
            return
        if args.simulate:
            simulate(args.simulate)
        groups, outcome, loci = read_input(source_path)
        results = {name: audit(groups, outcome, dosage, args.draws, args.seed)
                   for name, dosage in loci.items()}
        evidence = association_evidence(args.association, loci) if args.association else None
        adjust_interactions(results)
        estimable = sum(locus["full"]["beta"] is not None for locus in results.values())
        inferential = sum(locus["full"]["status"] == "ok" for locus in results.values())
        report = json.dumps({"status": "success" if estimable else "error",
                             "error": None if estimable else "No estimable candidate effects",
                             "association": evidence,
                             "total_loci": len(results), "estimable_loci": estimable,
                             "inferential_loci": inferential,
                             "draws": args.draws, "seed": args.seed,
                             "inference_screen": {
                                 "min_informative_carriers_per_allele": MIN_INFORMATIVE_CARRIERS,
                                 "max_partial_leverage": MAX_PARTIAL_LEVERAGE,
                             },
                             "inference_assumption": (
                                 "The HC1 and Wald tests assume independent samples; "
                                 "these models do not account for family or kinship correlation."
                             ),
                             "random_effect_range_definition": (
                                 "Empirical 2.5th and 97.5th percentiles of supported fits "
                                 "after dropping equally many random individuals."
                             ),
                             "loci": results}, indent=2, allow_nan=False)
        with args.out.open("x", encoding="utf-8") as stream:
            stream.write(report + "\n")
    except (ValueError, OSError, csv.Error) as error:
        parser.exit(1, f"Error: {error}\n")
    if not estimable:
        parser.exit(1, "Error: No estimable candidate effects. See the JSON report.\n")


if __name__ == "__main__":
    main()

