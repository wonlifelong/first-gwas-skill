"""Validate the group-adjusted candidate model and compare equal-size deletion references."""
import argparse
import csv
from pathlib import Path

import numpy as np
from stress import read_input, fit


def check_baseline(path):
    groups, trait, loci = read_input(path)
    for name, dosage in loci.items():
        valid = np.isfinite(dosage) & np.isfinite(trait)
        group, y, x = groups[valid], trait[valid], dosage[valid]
        model = fit(group, x, y)
        if model["status"] != "ok":
            raise ValueError(f"{name}: {model['status']}")
        design = np.column_stack([*(group == g for g in np.unique(group)), x])
        inverse = np.linalg.pinv(design)
        coef = inverse @ y
        residual = y - design @ coef
        stderr = np.linalg.norm(inverse[-1] * residual) * np.sqrt(len(y)/(len(y)-design.shape[1]))
        np.testing.assert_allclose([model["beta"], model["se"]], [coef[-1], stderr], rtol=1e-7, atol=1e-10)
        print(name, "N", len(x), "beta", round(coef[-1], 5), "SE", round(stderr, 5))


def benchmark(repeats, draws, output):
    rng = np.random.default_rng(20261201)
    families = np.repeat(np.arange(18), 8)
    group = families // 6
    kept = group != 0
    rows = []
    for shift in [0, 1]:
        hits = np.zeros(2, dtype=int)
        for _ in range(repeats):
            freq = rng.uniform(.1, .8, 18)
            x = rng.binomial(2, freq[families]).astype(float)
            y = (.4 + shift * (group == 0)) * x + rng.normal(size=18)[families] + rng.normal(size=len(x))
            model = fit(group[kept], x[kept], y[kept])
            if model["status"] != "ok":
                raise ValueError(f"Benchmark target fit failed: {model['status']}")
            target = model["beta"]
            for method in range(2):
                effects = []
                for _ in range(draws):
                    if method == 0:
                        index = rng.choice(len(x), kept.sum(), replace=False)
                    else:
                        index = np.isin(families, rng.choice(18, 12, replace=False))
                    model = fit(group[index], x[index], y[index])
                    if model["status"] != "ok":
                        raise ValueError(f"Benchmark reference fit failed: {model['status']}")
                    effects.append(model["beta"])
                low, high = np.quantile(effects, [.025, .975])
                hits[method] += target < low or target > high
        for name, count in zip(["individual", "whole_family"], hits):
            rows.append([shift, name, repeats, draws, count, count/repeats])
    with output.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["extra_group_effect","reference","simulations","draws","outside","rate"])
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=Path("demo.csv"))
    parser.add_argument("--repeats", type=int, default=100)
    parser.add_argument("--draws", type=int, default=100)
    parser.add_argument("--out", type=Path, default=Path("calibration-new.csv"))
    args = parser.parse_args()
    if args.repeats < 1 or args.draws < 1:
        parser.error("--repeats and --draws must be positive")
    try:
        if args.out.exists() or args.out.is_symlink():
            raise FileExistsError(f"Output path already exists: {args.out}")
        check_baseline(args.input)
        benchmark(args.repeats, args.draws, args.out)
    except (ValueError, OSError, AssertionError, KeyError) as error:
        parser.exit(1, f"Error: {error}\n")
