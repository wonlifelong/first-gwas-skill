"""Headless, reproducible plots for existing GWAS and candidate-audit results."""
import argparse
import csv
import json
import math
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy import special, stats
from probability import adjusted_p, threshold_p

from plot_data import association, chromosome_order, eigenvectors, read_table

COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9"]
MARKERS = ["o", "s", "^", "D", "v", "P"]


def draw_association(args, ax, out):
    zero_level = -math.log10(args.p_floor)
    rows, excluded = association(args.input, {k: getattr(args, k) for k in
                                              ("chrom", "snp", "pos", "p")}, zero_level, args.test)
    out.table("excluded", excluded, ["line", "chrom", "snp", "pos", "p_raw", "reason"])
    if not rows:
        raise ValueError("No valid association tests; see excluded.tsv")
    p = [row["p"] for row in rows]
    for row, (bonferroni, bh) in zip(rows, adjusted_p(p)):
        row.update(fdr=bh, bonferroni=bonferroni)
    if any(r["zero_censored"] for r in rows):
        observed = max((r["neglog10"] for r in rows if not r["zero_censored"]), default=0)
        for row in rows:
            if row["zero_censored"]:
                row["neglog10"] = max(zero_level, observed)
        out.meta["zero_p_note"] = "Reported zeros censored at plotting ceiling; exact P unknown"
    if args.kind == "qq":
        ordered = sorted(rows, key=lambda row: row["p"])
        n = len(ordered)
        order = np.arange(1, n + 1)
        expected = -np.log10(order / (n + 1))
        observed = [row["neglog10"] for row in ordered]
        if args.band:
            lower = -np.log10(stats.beta.ppf(.975, order, n + 1 - order))
            upper = -np.log10(stats.beta.ppf(.025, order, n + 1 - order))
            ax.fill_between(expected, lower, upper, alpha=.2, label="95% pointwise null band")
            for row, lo, hi in zip(ordered, lower, upper):
                row.update(null_low=lo, null_high=hi)
            ax.legend()
        for row, x in zip(ordered, expected):
            row["expected"] = x
        end = max(expected[0], observed[0])
        ax.plot([0, end], [0, end], color="0.45", linewidth=args.linewidth)
        ax.scatter(expected, observed, s=args.size, alpha=args.alpha, rasterized=n > 50000)
        if args.lambda_gc:
            if not all(p):
                out.meta["lambda_gc_note"] = "Omitted because the input contains reported zero P values"
            else:
                log_half_p = -np.array([row["neglog10"] for row in rows]) * math.log(10) - math.log(2)
                chi_square = special.ndtri_exp(log_half_p) ** 2
                value = float(np.median(chi_square) / stats.chi2.ppf(.5, 1))
                out.meta["lambda_gc"] = value
                ax.set_title(f"λGC = {value:.3f} (1 df)")
        ax.set(xlabel="Expected −log₁₀(P)", ylabel="Observed −log₁₀(P)")
    else:
        grouped = {}
        for row in rows:
            grouped.setdefault(row["chrom"], []).append(row)
        order = args.chrom_order or sorted(grouped, key=chromosome_order)
        if len(set(order)) != len(order) or set(order) != set(grouped):
            raise ValueError("--chrom-order must list each observed chromosome once")
        starts, ticks, offset = {}, [], 0
        for index, chrom in enumerate(order):
            subset = grouped[chrom]
            end = max(row["pos"] for row in subset)
            starts[chrom] = offset
            ticks.append(offset + (min(row["pos"] for row in subset) + end) / 2)
            xs = [offset + row["pos"] for row in subset]
            ys = [row["neglog10"] for row in subset]
            ax.scatter(xs, ys, color=args.colors[index % min(2, len(args.colors))],
                       s=args.size, alpha=args.alpha, linewidths=0, rasterized=len(rows) > 50000)
            for row, x in zip(subset, xs):
                row["x"] = x
            offset += end
        selected = {row["line"] for row in sorted(rows, key=lambda row: row["p"])[:args.top]}
        for row in rows:
            if row["line"] in selected or row["snp"] in args.label:
                ax.annotate(row["snp"], (row["x"], row["neglog10"]), fontsize=8)
        if args.fdr:
            passing = [r for r in rows if r["fdr"] <= threshold_p(args.fdr)]
            if passing:
                ax.scatter([r["x"] for r in passing], [r["neglog10"] for r in passing],
                           facecolors="none", edgecolors=args.colors[-1], s=args.size * 2,
                           linewidths=args.linewidth, label=f"BH FDR ≤ {args.fdr:g}")
        thresholds = [(args.threshold, "Specified P"), (args.bonferroni / len(rows), "Bonferroni")]
        for value, label in thresholds:
            if value:
                ax.axhline(-float(threshold_p(value).log10()), linestyle="--", color="0.35",
                           linewidth=args.linewidth, label=f"{label} = {value:.3g}")
        if ax.get_legend_handles_labels()[0]:
            ax.legend()
        ax.set_xticks(ticks, order, rotation=45 if len(order) > 12 else 0)
        ax.set(xlabel="Chromosome", ylabel="−log₁₀(P)")
        out.meta["chromosome_offsets"] = starts
    out.table("data", rows)
    out.meta.update(valid=len(rows), excluded=len(excluded))


def draw_pca(args, ax, out):
    vectors, iid_only = eigenvectors(args.input)
    eigen = np.loadtxt(args.eigenval, ndmin=1)
    if eigen.ndim != 1 or not len(eigen) or not np.isfinite(eigen).all() or np.any(eigen < 0):
        raise ValueError("Expected a nonnegative eigenvalue vector")
    components = len(next(iter(vectors.values())))
    if len(eigen) != components or max(args.pc) > components:
        raise ValueError("Eigenvalue count or requested PCs do not match eigenvec")
    total = args.total_variance
    if total is not None and (not math.isfinite(total) or total <= 0 or
                              total < eigen.sum() * (1 - 1e-8)):
        raise ValueError("Total variance must be positive and at least the supplied eigenvalue sum")
    groups = {}
    if args.groups:
        for _, row in read_table(args.groups):
            if not iid_only and "FID" not in row:
                raise ValueError("Grouping table requires FID when eigenvec has FID")
            key = ("" if iid_only else row["FID"], row["IID"])
            if key in groups:
                raise ValueError(f"Duplicate grouping ID: {key}")
            groups[key] = row[args.group_col]
    rows = [dict(fid=key[0], iid=key[1], group=groups.get(key, "Unassigned" if args.groups else "All"),
                 x=float(values[args.pc[0]-1]), y=float(values[args.pc[1]-1]))
            for key, values in vectors.items()]
    for index, label in enumerate(sorted({row["group"] for row in rows})):
        subset = [row for row in rows if row["group"] == label]
        points = np.array([(row["x"], row["y"]) for row in subset])
        color = args.colors[index % len(args.colors)]
        ax.scatter(*points.T, label=label, color=color, marker=MARKERS[index % len(MARKERS)],
                   alpha=args.alpha, s=args.size)
        if args.ellipse and len(points) > 2:
            values, rotation = np.linalg.eigh(np.cov(points.T))
            if values[0] > 0:
                t = np.linspace(0, 2 * np.pi, 181)
                curve = (rotation @ (np.sqrt(values * stats.chi2.ppf(.95, 2))[:, None]
                         * np.array([np.cos(t), np.sin(t)]))).T + points.mean(axis=0)
                ax.plot(*curve.T, color=color, linewidth=args.linewidth)
        if args.labels:
            for row in subset:
                ax.annotate(row["iid"], (row["x"], row["y"]), fontsize=7)
    labels = [f"PC{i}" + (f" ({100*eigen[i-1]/total:.2f}%)" if total is not None else "")
              for i in args.pc]
    ax.set(xlabel=labels[0], ylabel=labels[1])
    if args.groups:
        ax.legend()
    out.table("data", rows)
    out.meta.update(unmatched_vectors=len(vectors.keys()-groups.keys()) if args.groups else None,
                    unmatched_groups=len(groups.keys()-vectors.keys()), variance_total=total,
                    ellipse="95% fitted bivariate normal data ellipse, not a mean CI" if args.ellipse else None)


def draw_stress(args, ax, out):
    locus = json.loads(args.input.read_text(encoding="utf-8"))["loci"][args.locus]
    rows = []
    if args.kind == "forest":
        interaction = locus["interaction"]
        estimates = [("Full cohort", locus["full"]), *interaction["group_estimates"].items()]
        labels = []
        for i, (group, estimate) in enumerate(estimates):
            rows.append(dict(group=group, **estimate))
            labels.append(f"{group}  n={estimate['n']}  carriers={estimate['carriers']}  "
                          f"ALT/REF={estimate['alt_count']}/{estimate['ref_count']}")
            if estimate["beta"] is None:
                ax.text(.03, i, estimate["status"], transform=ax.get_yaxis_transform())
                continue
            lo, hi = estimate["ci95"]
            beta = estimate["beta"]
            ax.errorbar(beta, i, xerr=[[beta-lo], [hi-beta]], fmt="o",
                        color=args.colors[0], linewidth=args.linewidth, capsize=3)
            labels[-1] += f"  SE={estimate['se']:.3g}"
            if estimate.get("sparse_allele_support"):
                labels[-1] += "  (sparse allele support)"
        ax.axvline(0, color="0.45", linewidth=args.linewidth)
        ax.set_yticks(range(len(labels)), labels)
        ax.set_ylim(len(labels) - .5, -.5)
        ax.set_xlabel("Allele dosage effect β (nominal 95% HC1 interval)")
        p, holm = interaction["p"], interaction["p_holm"]
        out.meta["interaction"] = {"status": interaction["status"], "p": p, "p_holm": holm}
        ax.set_title(f"{args.locus}: interaction " + (f"P={p:.3g}, Holm={holm:.3g}"
                     if p is not None and holm is not None else interaction["status"]))
    else:
        comparison = locus["groups"][args.group]
        rows = [dict(draw=i, deletion_unit="individual", **row)
                for i, row in enumerate(comparison["random_runs"], 1)]
        effects = [row["beta"] for row in rows if row["beta"] is not None]
        if not effects:
            raise ValueError("No estimable random deletion draws")
        family = comparison.get("family_reference")
        family_effects = []
        if family:
            additions = [dict(draw=i, deletion_unit="family", **row)
                         for i, row in enumerate(family.get("random_runs", []), 1)]
            rows.extend(additions)
            family_effects = [row["beta"] for row in additions if row["beta"] is not None]
            out.meta["family_reference"] = {key: value for key, value in family.items()
                                            if key != "random_runs"}
        if args.style == "box":
            datasets = [effects, family_effects] if family_effects else [effects]
            ax.boxplot(datasets, orientation="horizontal",
                       tick_labels=["Individuals", "Families"][:len(datasets)])
        else:
            ax.hist(effects, bins="auto", color=args.colors[0], alpha=args.alpha, label="Random deletion")
            if family_effects:
                ax.hist(family_effects, bins="auto", color=args.colors[-1], alpha=min(.45, args.alpha),
                        label="Random whole-family deletion")
        if family_effects:
            ax.axvspan(*family["random_effect_range"], color=args.colors[-1], alpha=.15,
                       label="95% family deletion reference")
        reference = comparison["random_effect_range"]
        if reference:
            ax.axvspan(*reference, color="0.6", alpha=.2, label="95% empirical reference")
        for key, row, color in (("Full cohort", locus["full"], args.colors[0]),
                                ("Group omitted", comparison["left_out"], args.colors[-1])):
            if row["beta"] is not None:
                ax.axvline(row["beta"], color=color, linewidth=args.linewidth, label=key)
            else:
                ax.text(.02, .98 if key == "Full cohort" else .90,
                        f"{key}: {row['status']}", transform=ax.transAxes, va="top")
        ax.set(xlabel="Allele dosage effect β", title=f"{args.locus} · omitted {args.group}")
        ax.legend()
        out.meta.update(reference=reference, random_estimable=len(effects),
                        full=locus["full"], left_out=comparison["left_out"])
    out.table("data", rows)


def draw_qc(args, ax, out):
    rows = [row for _, row in read_table(args.input)] if args.metric != "scree" else [
        {"eigenvalue": value} for value in np.loadtxt(args.input, ndmin=1)]
    columns = {"samples": "samples", "variants": "variants", "sample-missing": "F_MISS",
               "variant-missing": "F_MISS", "maf": "MAF", "scree": "eigenvalue", "phenotype": args.column}
    column = columns[args.metric]
    values, rejected = [], []
    for index, row in enumerate(rows):
        token = str(row[column])
        if token.upper() in {"NA", ".", "NAN", ""}:
            rejected.append(dict(row=index+1, value=token, reason="missing"))
            continue
        value = float(token)
        if not math.isfinite(value):
            raise ValueError(f"Non-finite value at row {index+1}")
        limits = {"sample-missing": (0, 1), "variant-missing": (0, 1), "maf": (0, .5)}
        if args.metric in limits and not limits[args.metric][0] <= value <= limits[args.metric][1]:
            raise ValueError(f"Value outside the range for {args.metric} at row {index+1}")
        values.append(dict(x=row.get("stage", index+1), value=value))
    if not values:
        raise ValueError("No numeric values")
    numbers = [row["value"] for row in values]
    if args.metric in {"samples", "variants", "scree"}:
        ax.plot([row["x"] for row in values], numbers, marker="o", linewidth=args.linewidth)
    else:
        ax.hist(numbers, bins="auto", color=args.colors[0], alpha=args.alpha)
    ax.set(xlabel=args.metric, ylabel=column if args.metric in {"samples", "variants", "scree"} else "Count")
    out.table("data", values)
    out.table("excluded", rejected, ["row", "value", "reason"])


class Output:
    def __init__(self, path, args):
        self.path = path
        self.meta = {"parameters": vars(args), "python": platform.python_version(),
                     "matplotlib": matplotlib.__version__, "numpy": np.__version__, "scipy": scipy.__version__}

    def table(self, name, rows, columns=None):
        if columns is None:
            columns = list(dict.fromkeys(key for row in rows for key in row))
        with (self.path / f"{name}.tsv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, columns, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

    def finish(self, status, error=None):
        self.meta.update(status=status, error=error)
        (self.path / "run.json").write_text(json.dumps(self.meta, default=str, allow_nan=False,
                                                       ensure_ascii=False, indent=2), encoding="utf-8")


def probability(value):
    p = float(value)
    if not 0 < p <= 1:
        raise argparse.ArgumentTypeError("Expected a probability in (0, 1]")
    return p


def parser_for_plot():
    parser = argparse.ArgumentParser(description=__doc__)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("input", type=Path)
    common.add_argument("--out", type=Path, required=True, help="New output directory")
    common.add_argument("--format", choices=["pdf", "svg", "png", "tiff"], nargs="+", default=["pdf"])
    common.add_argument("--dpi", type=int, default=600)
    common.add_argument("--figsize", type=float, nargs=2, default=[9, 5])
    common.add_argument("--font", default="Times New Roman")
    common.add_argument("--colors", nargs="+", default=COLORS)
    common.add_argument("--size", type=float, default=10)
    common.add_argument("--alpha", type=probability, default=.75)
    common.add_argument("--linewidth", type=float, default=1)
    for field in ("title", "xlabel", "ylabel"):
        common.add_argument("--" + field)
    plots = parser.add_subparsers(dest="kind", required=True)
    for name in ("manhattan", "qq"):
        sub = plots.add_parser(name, parents=[common])
        for key in ("chrom", "snp", "pos", "p"):
            sub.add_argument("--" + key)
        sub.add_argument("--test", default="ADD")
        sub.add_argument("--p-floor", type=probability, default=1e-300)
        sub.add_argument("--band", action="store_true")
        sub.add_argument("--lambda-gc", action="store_true", help="Assert that tests use a 1-df reference")
        sub.add_argument("--chrom-order", nargs="+")
        sub.add_argument("--threshold", type=threshold_p)
        sub.add_argument("--bonferroni", type=probability, default=0)
        sub.add_argument("--fdr", type=threshold_p)
        sub.add_argument("--label", nargs="*", default=[])
        sub.add_argument("--top", type=int, default=0)
        sub.set_defaults(draw=draw_association)
    pca = plots.add_parser("pca", parents=[common])
    pca.add_argument("--eigenval", required=True, type=Path)
    pca.add_argument("--groups", type=Path)
    pca.add_argument("--group-col", default="group")
    pca.add_argument("--pc", type=int, nargs=2, default=[1, 2])
    pca.add_argument("--total-variance", type=float)
    pca.add_argument("--ellipse", action="store_true")
    pca.add_argument("--labels", action="store_true")
    pca.set_defaults(draw=draw_pca)
    for name in ("forest", "sensitivity"):
        sub = plots.add_parser(name, parents=[common])
        sub.add_argument("--locus", required=True)
        if name == "sensitivity":
            sub.add_argument("--group", required=True)
            sub.add_argument("--style", choices=["hist", "box"], default="hist")
        sub.set_defaults(draw=draw_stress)
    qc = plots.add_parser("qc", parents=[common])
    qc.add_argument("--metric", required=True, choices=["samples", "variants", "sample-missing",
                                                       "variant-missing", "maf", "scree", "phenotype"])
    qc.add_argument("--column", default="trait")
    qc.set_defaults(draw=draw_qc)
    combo = plots.add_parser("combine", parents=[common])
    combo.add_argument("--columns", type=int, default=2)
    return parser, common, plots


def main():
    parser, common, plots = parser_for_plot()
    add_extensions(common, plots)
    args = parser.parse_args()
    if (any(not math.isfinite(value) or value <= 0 for value in [*args.figsize, args.size, args.linewidth])
            or args.dpi <= 0 or min(getattr(args, "pc", [1])) <= 0 or getattr(args, "top", 0) < 0):
        parser.error("Sizes, DPI and PC indices must be positive; top must be nonnegative")
    out = None
    try:
        args.out.mkdir(parents=True)
        draw = getattr(args, "draw", None)
        if draw:
            del args.draw
        out = Output(args.out, args)
        from matplotlib import font_manager
        available = {font.name for font in font_manager.fontManager.ttflist}
        family = [name for name in (args.font, "Noto Sans CJK SC", "Microsoft YaHei",
                                    "DejaVu Sans") if name in available]
        plt.rcParams.update({"font.family": family, "pdf.fonttype": 42})
        out.meta["font_families"] = family
        if args.kind == "combine":
            fig = combine(parser, args, out)
        else:
            fig, ax = plt.subplots(figsize=args.figsize, layout="constrained")
            draw(args, ax, out)
            labels(args, ax)
        for extension in args.format:
            fig.savefig(args.out / f"figure.{extension}", dpi=args.dpi)
        plt.close(fig)
        out.finish("success")
    except (ValueError, OSError, KeyError, ArithmeticError) as error:
        if out:
            out.finish("error", str(error))
        parser.exit(1, f"Error: {error}\n")


def labels(args, ax):
    for field in ("title", "xlabel", "ylabel"):
        if getattr(args, field):
            getattr(ax, "set_" + field)(getattr(args, field))


def combine(parser, args, out):
    panels = json.loads(args.input.read_text(encoding="utf8"))
    if not isinstance(panels, list) or not panels or not 1 <= args.columns <= len(panels):
        raise ValueError("Provide a nonempty panel array and a valid column count")
    assignments = []
    for number, tokens in enumerate(panels, 1):
        if (not isinstance(tokens, list) or not tokens or not all(isinstance(t, str) for t in tokens)
                or tokens[0] == "combine" or "--out" in tokens or any(t.startswith("--out=") for t in tokens)):
            raise ValueError(f"Invalid panel {number}: use plot arguments without --out or nested combine")
        path = args.out / f"panel-{number}"
        config = parser.parse_args([*tokens, "--out", str(path)])
        if min(getattr(config, "pc", [1])) <= 0:
            raise ValueError(f"Invalid PC index in panel {number}")
        draw = config.draw
        del config.draw
        assignments.append((path, config, draw))
    fig, axs = plt.subplots(math.ceil(len(panels)/args.columns), args.columns,
                            squeeze=False, figsize=args.figsize, layout="constrained")
    for ax, (path, config, draw) in zip(axs.flat, assignments):
        path.mkdir()
        record = Output(path, config)
        draw(config, ax, record)
        labels(config, ax)
        record.finish("success")
    for ax in list(axs.flat)[len(panels):]:
        ax.remove()
    if args.title:
        fig.suptitle(args.title)
    out.meta["panels"] = [str(path/"run.json") for path, _, _ in assignments]
    return fig


def add_extensions(common, plots):
    from plot_extra import register
    register(common, plots)


if __name__ == "__main__":
    main()
