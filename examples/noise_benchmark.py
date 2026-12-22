"""Reproducible quantitative-trait OLS noise benchmark."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import t

MIN_CONFIDENCE = .9
MAX_MISSING = .15


def scan(dosage, trait, sample_keep, marker_keep):
    results = []
    for index, marker in enumerate(dosage.T):
        keep = sample_keep & np.isfinite(marker)
        n = int(keep.sum())
        beta = p = None
        if marker_keep[index] and n > 2 and np.ptp(marker[keep]) > 0:
            x = marker[keep] - marker[keep].mean()
            y = trait[keep] - trait[keep].mean()
            xx = x @ x
            beta = float(x @ y / xx)
            residual = y - beta * x
            se = np.sqrt((residual @ residual) / ((n - 2) * xx))
            p = float(2 * t.sf(abs(beta / se), n - 2))
        results.append(dict(marker=index, n=n, beta=beta, p=p))
    return results


def benchmark(out, seed):
    rng = np.random.default_rng(seed)
    n, m = 480, 240
    origin = rng.integers(0, 2, n)
    batch = np.where(rng.random(n) < .9, origin, 1 - origin)
    frequencies = rng.uniform(.15, .45, m) + .25 * origin[:, None]
    dosage = rng.binomial(2, frequencies).astype(float)
    trait = .55 * dosage[:, 0] + rng.normal(size=n)
    wrong = rng.random(dosage.shape) < .12
    miscalled = np.where(wrong, (dosage + 1) % 3, dosage)
    missing = rng.random(dosage.shape) < np.where(batch[:, None] == 1, .08, .02)
    miscalled[missing] = np.nan
    confidence = np.where(wrong, .7, .99)
    confidence[missing] = np.nan
    filtered = np.where(confidence >= MIN_CONFIDENCE, miscalled, np.nan)
    # Fixed order: mask calls, remove samples, then remove markers.
    sample_keep = np.isnan(filtered).mean(axis=1) <= MAX_MISSING
    marker_keep = np.isnan(filtered[sample_keep]).mean(axis=0) <= MAX_MISSING
    all_samples, all_markers = np.ones(n, bool), np.ones(m, bool)
    scenarios = [
        ("baseline", dosage, trait, all_samples, all_markers),
        ("phenotype_error", dosage, trait + rng.normal(0, 2, n), all_samples, all_markers),
        ("batch_shift", dosage, trait + 2 * batch, all_samples, all_markers),
        ("genotype_error", miscalled, trait, all_samples, all_markers),
        ("genotype_error_qc", filtered, trait, sample_keep, marker_keep),
    ]
    out.mkdir()
    with (out / "calls.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["IID", "marker", "true", "observed", "confidence", "after_mask",
                         "sample_kept", "marker_kept"])
        for i, j in np.ndindex(dosage.shape):
            writer.writerow([i, j, dosage[i, j], miscalled[i, j], confidence[i, j],
                             filtered[i, j], int(sample_keep[i]), int(marker_keep[j])])
    report = {}
    hits = set()
    fig, ax = plt.subplots(figsize=(6, 5))
    for name, x, y, eligible, markers in scenarios:
        rows = scan(x, y, eligible, markers)
        threshold = .05 / m
        current = {row["marker"] for row in rows if row["p"] is not None and row["p"] <= threshold}
        if name == "baseline":
            hits = current
        p = sorted(row["p"] for row in rows if row["p"] is not None)
        expected = -np.log10((np.arange(len(p)) + .5) / len(p))
        observed = -np.log10(np.maximum(p, np.finfo(float).tiny))
        ax.plot(expected, observed, ".", ms=3, label=name)
        report[name] = dict(causal=rows[0], significant=sorted(current),
                            gained=sorted(current - hits), lost=sorted(hits - current),
                            tested=len(p), retained_samples=int(eligible.sum()),
                            n_range=[min(row["n"] for row in rows if row["p"] is not None),
                                     max(row["n"] for row in rows if row["p"] is not None)],
                            markers=rows)
    extent = ax.get_xlim()[1]
    ax.plot([0, extent], [0, extent], "--", color="gray")
    ax.set(xlabel="Expected -log10(p)", ylabel="Observed -log10(p)")
    ax.legend()
    fig.savefig(out / "qq.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    with (out / "phenotypes.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["IID", "origin", "batch", *(name for name, *_ in scenarios)])
        for i in range(n):
            writer.writerow([i, origin[i], batch[i], *(y[i] for _, _, y, _, _ in scenarios)])
    (out / "report.json").write_text(json.dumps(
        dict(seed=seed, threshold=threshold, min_confidence=MIN_CONFIDENCE,
             max_missing=MAX_MISSING, scenarios=report), indent=2, allow_nan=False), encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=4417)
    args = parser.parse_args()
    benchmark(args.out, args.seed)
