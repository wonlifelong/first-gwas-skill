"""Plot PLINK 1.9 results and candidate SNP data. Requires NumPy and Matplotlib."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
import math
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plot_theme as theme
from audit import sample_table
from chord import chord_plot
from heatmap import heatmap_plot
from io_utils import additive_records, association_header
from regional import plot_region
from stress import read_input


def association(path):
    rows = []
    skipped = 0
    with path.open(encoding="utf-8-sig") as stream:
        header = association_header(stream)
        if not {"CHR", "BP", "SNP"}.issubset(header):
            raise ValueError("Association table needs CHR, BP, SNP, TEST and P")
        for row, p in additive_records(stream, header, exact=True):
            if p is None:
                skipped += 1
                continue
            bp = int(row["BP"])
            rows.append((row["CHR"], bp, p))
    if not rows:
        raise ValueError("No valid additive tests to plot")
    return rows, skipped


def qq_messages(count):
    messages = ["QQ calibration requires all tested markers from one analysis. "
                "Input completeness cannot be verified from this table."]
    if count < 100:
        messages.append(f"Only {count} valid tests; tail assessment has limited resolution. "
                        "The 100-test warning is a display heuristic.")
    return messages


def association_plot(args, metadata=None):
    microbial = args.kind == "qq" and getattr(args, "input_format", None) == "microbe"
    flags, diagnostic_caption = {}, ""
    if microbial:
        from microbe_io import plot_diagnostics, probability, read_plot_report, results
        report = read_plot_report(args.input.parent/"report.json")
        if not isinstance(report, dict) or report.get("published") is not True or report.get("result_sha256") != file_digest(args.input):
            raise ValueError("QQ requires the complete published microbial table and its report")
        rows = list(results(args.input, ["P", "STATUS"]))
        if rows and ("fit_diagnostics_version" in report or
                     {"FEATURE", "FIT_STATUS", "CONVERGENCE_STATUS", "SINGULAR"}.intersection(rows[0])):
            flags, diagnostic_caption = plot_diagnostics(rows, metadata, report, args.input.parent)
        valid_rows = [row for row in rows if row["STATUS"] == "ok"]
        p = np.array([Decimal(probability(row["P"])) for row in valid_rows])
        if not len(p) or len(rows) != report["planned_tests"] or len(p) != report["valid_tests"]:
            raise ValueError("Incomplete or empty microbial test family")
        skipped = len(rows)-len(p)
    else:
        rows, skipped = association(args.input)
        p = np.array([row[2] for row in rows])
    family = "microbial" if microbial else "ADD"
    zero_count = int((p == 0).sum())
    if metadata is not None:
        metadata["association_counts"] = {
            ("valid_microbe_tests" if microbial else "valid_additive_tests"): len(p), "missing_p": skipped, "zero_p": zero_count}
        if args.kind == "qq":
            metadata.setdefault("warnings", []).extend(qq_messages(len(p)))
    observed = np.array(theme.p_heights(p, args.threshold if args.kind == "manhattan" else None))
    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    if args.kind == "qq":
        expected = -np.log10((np.arange(len(p)) + .5) / len(p))
        order = np.argsort(p, kind="stable")
        ax.scatter(expected, observed[order], s=12, color=theme.PRIMARY_TEAL)
        if flags:
            marked = np.array([valid_rows[i]["FEATURE"] in flags for i in order])
            if marked.any():
                ax.scatter(expected[marked], observed[order][marked], s=48, facecolors="none",
                           edgecolors=theme.THRESHOLD_RED, linewidths=1.2, zorder=3)
                diagnostic_caption += "\nRed rings mark tests with model warnings"
        if zero_count:
            ax.scatter(expected[:zero_count], observed[order[:zero_count]], marker="^",
                       color=theme.PRIMARY_TEAL, s=26)
        limit = expected.max()
        ax.plot([0, limit], [0, limit], color=theme.NEUTRAL_GRAY, linestyle="--")
        ax.set(xlabel="Expected -log10(P)", ylabel="Observed -log10(P)")
    else:
        chromosomes = sorted(set(row[0] for row in rows),
                             key=lambda value: (0, int(value)) if value.isdigit() else (1, value))
        offset = 0
        ticks = []
        for index, chrom in enumerate(chromosomes):
            selected = np.array([row[0] == chrom for row in rows])
            bp = np.array([row[1] for row in rows])[selected]
            ax.scatter(bp + offset, observed[selected], s=10,
                       color=[theme.PRIMARY_STEEL, theme.PRIMARY_TEAL][index % 2], rasterized=True)
            if zero_count:
                zeros = p[selected] == 0
                if zeros.any():
                    ax.scatter(bp[zeros] + offset, observed[selected][zeros], marker="^", s=26,
                               color=[theme.PRIMARY_STEEL, theme.PRIMARY_TEAL][index % 2])
            ticks.append(offset + (bp.min() + bp.max()) / 2)
            offset += max(int(bp.max()), 1) * 1.04
        ax.set_xticks(ticks, chromosomes, rotation=45)
        ax.set(xlabel="Chromosome", ylabel="-log10(P)")
        ax.axhline(-math.log10(args.threshold), color=theme.THRESHOLD_RED, linestyle="--",
                   label=f"P = {args.threshold:g}")
        ax.legend()
    ax.set_title(args.title or args.kind.upper())
    caption = (f"{len(p):,} valid {family} tests; {skipped:,} missing P values; "
               f"{zero_count} zero P values")
    if zero_count:
        caption += " (triangles above scale, exact magnitudes unknown)"
    if args.kind == "qq":
        caption += "\nUse all tested markers from one analysis; input completeness is unverified."
        for message in qq_messages(len(p)):
            print("Warning: " + message, file=sys.stderr)
    if diagnostic_caption:
        caption += "\n" + diagnostic_caption
    fig.supxlabel(caption, fontsize=theme.TICK_SIZE)
    theme.apply_publication_style(ax, grid=True)
    return fig


def file_digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def provenance(args):
    sources = {"input": {"name": args.input.name, "sha256": file_digest(args.input)}}
    for key in ("groups", "ld", "annotation"):
        source = getattr(args, key, None)
        if source:
            sources[key] = {"name": source.name, "sha256": file_digest(source)}
    parameters = {key: (value.name if isinstance(value, Path) else value) for key, value in vars(args).items()
                  if key not in {"input", "out", "groups"}}
    command = ["python", "plot.py", args.kind, "--input", args.input.name,
               "--out", args.out.name]
    if getattr(args, "groups", None):
        command.extend(["--groups", args.groups.name])
    for key, value in parameters.items():
        if key != "kind" and value is not None:
            command.extend(["--" + key.replace("_", "-"), str(value)])
    helpers = ["gwas.py", "audit.py", "stress.py", "regional.py", "annotate.py", "io_utils.py", "plot_theme.py"]
    if getattr(args, "input_format", None) in {"microbe", "effects"}:
        helpers.append("microbe_io.py")
        if args.input_format == "microbe" or (args.input.parent/"report.json").exists():
            sources["report"] = {"name": "report.json", "sha256": file_digest(args.input.parent/"report.json")}
        for name in ("singularity.tsv", "convergence.tsv"):
            path = args.input.parent/name
            if path.exists():
                sources[name] = {"name": name, "sha256": file_digest(path)}
    if args.kind in {"chord", "heatmap"}:
        helpers.append(f"{args.kind}.py")
    return {
        "theme_version": theme.THEME_VERSION, "dpi": args.dpi,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "sources": sources, "parameters": parameters,
        "command_argv_using_basenames": command,
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "matplotlib": matplotlib.__version__},
        "plot_script_sha256": file_digest(Path(__file__)),
        "helper_script_sha256": {
            name: file_digest(Path(__file__).with_name(name))
            for name in helpers
        },
        "model_description_source": "user supplied; upstream model not independently verified",
    }


def pca_plot(args):
    samples, coordinates = [], []
    seen = set()
    with args.input.open(encoding="utf-8-sig") as stream:
        lines = [line.split() for line in stream if line.strip()]
    if not lines:
        raise ValueError("Empty eigenvector file")
    header = lines[0][0].lstrip("#") == "FID"
    width = len(lines[0])
    x_index, y_index = args.x_pc + 1, args.y_pc + 1
    if header:
        names = [name.lstrip("#") for name in lines[0]]
        if len(set(names)) != width or names[:2] != ["FID", "IID"]:
            raise ValueError("Invalid or duplicate eigenvector column names")
        wanted = [f"PC{args.x_pc}", f"PC{args.y_pc}"]
        if any(name not in names for name in wanted):
            raise ValueError("Requested PC column is missing")
        x_index, y_index = [names.index(name) for name in wanted]
    for row in lines[int(header):]:
        if len(row) != width or max(x_index, y_index) >= width:
            raise ValueError("Inconsistent eigenvector columns or unavailable PC")
        key = tuple(row[:2])
        if key in seen:
            raise ValueError(f"Duplicate FID/IID: {key}")
        seen.add(key)
        samples.append(key)
        coordinates.append([float(row[x_index]), float(row[y_index])])
    xy = np.array(coordinates)
    if not len(xy) or not np.isfinite(xy).all():
        raise ValueError("No finite PCA coordinates")
    groups = ["All samples"] * len(samples)
    if args.groups:
        table = sample_table(args.groups, ["group"])
        if any(key not in table or not table[key][0] for key in samples):
            raise ValueError("Group table must contain a nonempty group for every PCA sample")
        groups = [table[key][0] for key in samples]
    fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
    labels = sorted(set(groups))
    for group, color in zip(labels, theme.discrete_palette(len(labels))):
        mask = np.array(groups) == group
        ax.scatter(xy[mask, 0], xy[mask, 1], s=22, color=color, alpha=.8, label=f"{group} (n={mask.sum()})")
    ax.set(xlabel=f"PC{args.x_pc}", ylabel=f"PC{args.y_pc}", title=args.title or "Sample structure")
    ax.legend(fontsize=theme.TICK_SIZE, loc="upper left", bbox_to_anchor=(1, 1))
    theme.apply_publication_style(ax, grid=True)
    return fig


def genotype_plot(args):
    ploidy = getattr(args, "ploidy", 2)
    if ploidy < 2:
        raise ValueError("--ploidy must be at least 2")
    groups, trait, loci = read_input(args.input, min_groups=1, ploidy=ploidy)
    if args.marker not in loci:
        raise ValueError(f"Unknown marker: {args.marker}")
    dosage = loci[args.marker]
    valid = np.isfinite(trait) & np.isfinite(dosage)
    if not valid.any():
        raise ValueError("No complete genotype/trait pairs")
    fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
    counts = []
    rng = np.random.default_rng(2026)
    for dose in range(ploidy + 1):
        mask = valid & (dosage == dose)
        counts.append(int(mask.sum()))
        if mask.any():
            ax.boxplot([trait[mask]], positions=[dose], widths=.4, showfliers=False)
    labels = sorted(set(groups[valid]))
    for group, color in zip(labels, theme.discrete_palette(len(labels))):
        mask = valid & (groups == group)
        ax.scatter(dosage[mask] + rng.uniform(-.12, .12, mask.sum()), trait[mask],
                   s=16, color=color, alpha=.65, label=group)
    ax.set_xticks(range(ploidy + 1), [f"{dose}\nn={count}" for dose, count in enumerate(counts)])
    ax.set(xlabel="Counted-allele dosage", ylabel=args.trait_label,
           title=args.title or args.marker)
    ax.legend(fontsize=theme.TICK_SIZE, loc="upper left", bbox_to_anchor=(1, 1))
    fig.supxlabel("Raw complete-case trait values; boxes and points show unadjusted distributions.",
                  fontsize=theme.TICK_SIZE)
    theme.apply_publication_style(ax, grid=True)
    return fig


def sensitivity_plot(args):
    with args.input.open(encoding="utf-8-sig") as stream:
        report = json.load(stream)
    if args.marker not in report["loci"]:
        raise ValueError(f"Unknown marker: {args.marker}")
    locus = report["loci"][args.marker]
    comparisons = locus["groups"]
    if not comparisons:
        raise ValueError("No group-deletion results")
    fig, ax = plt.subplots(figsize=(9, max(4.5, len(comparisons) * .6 + 2)), layout="constrained")
    labels = []
    for y, (group, item) in enumerate(comparisons.items()):
        estimate = item["left_out"]
        supported = item["random_estimable"]
        labels.append(f"{group} (n={estimate['n']}; supported draws {supported}/{report['draws']})")
        interval = item["random_effect_range"]
        if interval is not None:
            ax.plot(interval, [y, y], color=theme.PRIMARY_STEEL, linewidth=4)
        if estimate["beta"] is not None:
            ax.scatter(estimate["beta"], y, color=theme.PRIMARY_TEAL,
                       marker="o" if estimate["status"] == "ok" else "x", zorder=3)
        else:
            ax.text(.98, y, "Not estimable", transform=ax.get_yaxis_transform(),
                    ha="right", fontsize=theme.TICK_SIZE)
    if locus["full"]["beta"] is not None:
        ax.axvline(locus["full"]["beta"], color=theme.NEUTRAL_GRAY, linestyle="--", label="Full fit")
        ax.legend(loc="upper left", bbox_to_anchor=(1, 1))
    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()
    ax.set(xlabel=f"Effect on {args.trait_label} per counted allele",
           ylabel="Omitted group", title=args.title or args.marker)
    fig.supxlabel("Bars: empirical random-deletion range (2.5th–97.5th percentiles).\n"
                  "Dot: supported fit; cross: descriptive slope with inference suppressed.", fontsize=theme.TICK_SIZE)
    theme.apply_publication_style(ax, grid=True)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="kind", required=True)
    for kind in ("manhattan", "qq", "pca", "genotype", "sensitivity", "regional", "chord", "heatmap"):
        command = commands.add_parser(kind)
        command.add_argument("--input", type=Path, required=True)
        command.add_argument("--out", type=Path, required=True, help="New PNG, PDF or SVG file")
        command.add_argument("--title")
        command.add_argument("--dpi", type=int, default=theme.DEFAULT_DPI, help="Export resolution (default 300)")
        command.add_argument("--model-description", default="unspecified",
                             help="Optional description of the upstream analysis for provenance")
        if kind == "chord":
            command.add_argument("--input-format", choices=["auto", "matrix", "edges"], default="auto")
            command.add_argument("--max-sectors", type=int, default=15)
        if kind == "qq":
            command.add_argument("--input-format", choices=["association", "microbe"], default="association")
        if kind == "heatmap":
            command.add_argument("--input-format", choices=["auto", "matrix", "ld", "effects"], default="auto")
            command.add_argument("--labels", choices=["none", "rows", "columns", "both"], default="none")
            command.add_argument("--triangle", choices=["full", "upper", "lower"], default="full")
            command.add_argument("--scale", choices=["auto", "correlation", "sequential"], default="auto")
        if kind in {"manhattan", "regional"}:
            command.add_argument("--threshold", type=float, required=True)
        if kind == "regional":
            command.add_argument("--ld", type=Path, required=True)
            command.add_argument("--lead", required=True)
            command.add_argument("--window-bp", type=int, default=250000)
            command.add_argument("--annotation", type=Path)
            command.add_argument("--build", required=True)
        if kind == "pca":
            command.add_argument("--groups", type=Path, help="Whitespace/TSV table with FID IID group")
            command.add_argument("--x-pc", type=int, default=1)
            command.add_argument("--y-pc", type=int, default=2)
        if kind == "genotype":
            command.add_argument("--ploidy", type=int, default=2)
        if kind in ("genotype", "sensitivity"):
            command.add_argument("--marker", required=True)
            command.add_argument("--trait-label", default="Trait")
    args = parser.parse_args()
    fig = None
    try:
        if args.dpi <= 0:
            raise ValueError("--dpi must be positive")
        if args.out.suffix.lower() not in {".png", ".pdf", ".svg"}:
            raise ValueError("Output extension must be PNG, PDF or SVG")
        if args.out.exists():
            raise ValueError("Output already exists; choose a new filename")
        sidecar = Path(str(args.out) + ".json")
        if sidecar.exists():
            raise ValueError("Provenance file already exists; choose a new filename")
        if args.kind in {"manhattan", "regional"} and not 0 < args.threshold <= 1:
            raise ValueError("Threshold must be in (0, 1]")
        if args.kind == "pca" and (min(args.x_pc, args.y_pc) < 1 or args.x_pc == args.y_pc):
            raise ValueError("Choose two distinct positive PC numbers")
        handlers = {"regional": plot_region,"manhattan": association_plot, "qq": association_plot,
                    "pca": pca_plot, "genotype": genotype_plot, "sensitivity": sensitivity_plot}
        metadata = provenance(args)
        if args.kind == "chord":
            fig = chord_plot(args, metadata)
        elif args.kind == "heatmap":
            fig = heatmap_plot(args, metadata)
        elif args.kind in {"manhattan", "qq"}:
            fig = association_plot(args, metadata)
        else:
            fig = handlers[args.kind](args)
        if provenance(args)["sources"] != metadata["sources"]:
            raise ValueError("Input changed while plotting; rerun with stable input files")
        args.out.parent.mkdir(parents=True, exist_ok=True)
        created = []
        try:
            with sidecar.open("x", encoding="utf-8") as record:
                created.append(sidecar)
                row_map = metadata.get("heatmap", {}).pop("row_map", None)
                if row_map:
                    mapping = Path(str(args.out) + ".rows.tsv")
                    with mapping.open("x", encoding="utf-8", newline="") as table:
                        created.append(mapping)
                        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
                        writer.writerow(("ROW", "FEATURE", "FLAGS"))
                        writer.writerows(row_map)
                    metadata["heatmap"]["row_table"] = mapping.name
                with args.out.open("xb") as stream:
                    created.append(args.out)
                    fig.savefig(stream, format=args.out.suffix[1:].lower(), dpi=args.dpi,
                                **({"bbox_inches": "tight"} if args.kind in {"chord", "heatmap"} else {}))
                metadata["output"] = {"name": args.out.name, "sha256": file_digest(args.out)}
                json.dump(metadata, record, indent=2, allow_nan=False)
                record.write("\n")
        except Exception:
            for path in created:
                path.unlink()
            raise
    except (ValueError, OSError, KeyError, TypeError) as error:
        parser.exit(1, f"Error: {error}\n")
    finally:
        if fig is not None:
            plt.close(fig)


if __name__ == "__main__":
    main()
