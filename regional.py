"""Regional association plot colored by lead-SNP LD from a PLINK .ld table."""
import heapq
import math

import matplotlib.pyplot as plt

import plot_theme as theme
from io_utils import association_header, additive_records
from annotate import read_genes


def read_region(args):
    if args.window_bp < 1:
        raise ValueError("Regional window must be positive")
    records = {}
    with args.input.open(encoding="utf-8-sig") as stream:
        header = association_header(stream)
        if not {"CHR", "BP", "SNP"}.issubset(header):
            raise ValueError("Regional plots require CHR BP SNP columns")
        for row, p in additive_records(stream, header, exact=True):
            snp = row["SNP"]
            if snp in records:
                raise ValueError("Regional SNP IDs must be unique")
            if int(row["BP"]) < 1:
                raise ValueError("Regional plots require positive 1-based coordinates")
            records[snp] = (row["CHR"], int(row["BP"]), p)
    if args.lead not in records or records[args.lead][2] is None:
        raise ValueError("Lead SNP must have a valid association P value")
    chrom, position, _ = records[args.lead]
    low, high = max(1, position-args.window_bp), position+args.window_bp
    region = {snp: row for snp, row in records.items()
              if row[0] == chrom and low <= row[1] <= high and row[2] is not None}
    ld = {args.lead: 1.}
    seen = set()
    with args.ld.open(encoding="utf-8-sig") as stream:
        names = stream.readline().split()
        required = {"CHR_A", "BP_A", "SNP_A", "CHR_B", "BP_B", "SNP_B", "R2"}
        if len(names) != len(set(names)) or not required.issubset(names):
            raise ValueError("LD table requires PLINK CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2")
        for line in stream:
            fields = line.split()
            if not fields:
                continue
            if len(fields) != len(names):
                raise ValueError("Malformed LD row")
            row = dict(zip(names, fields))
            if args.lead not in (row["SNP_A"], row["SNP_B"]):
                continue
            side = "B" if row["SNP_A"] == args.lead else "A"
            other = row["SNP_" + side]
            pair = tuple(sorted((row["SNP_A"], row["SNP_B"])))
            if pair in seen:
                raise ValueError("Duplicate lead LD pair")
            seen.add(pair)
            for suffix in ("A", "B"):
                snp = row["SNP_" + suffix]
                if snp in records and (row["CHR_"+suffix], int(row["BP_"+suffix])) != records[snp][:2]:
                    raise ValueError("LD and association coordinates disagree for " + snp)
            if row["R2"].upper() in {"NA", "NAN", "."}:
                continue
            value = float(row["R2"])
            if not math.isfinite(value) or not 0 <= value <= 1:
                raise ValueError("LD r2 must be finite and between 0 and 1")
            if other in region:
                ld[other] = value
    if not seen:
        raise ValueError("LD table contains no pairs involving the lead SNP")
    return region, ld, chrom, low, high


def pack_intervals(intervals):
    """Assign closed intervals to a minimum number of rows, in input order."""
    rows = [0] * len(intervals)
    active = []
    for index, (left, right) in sorted(enumerate(intervals), key=lambda item: item[1]):
        if active and active[0][0] < left:
            _, row = heapq.heappop(active)
        else:
            row = len(active)
        heapq.heappush(active, (right, row))
        rows[index] = row
    return rows


def _draw_genes(ax, genes, low, high):
    ax.set(yticks=[], ylabel="Genes")
    theme.apply_publication_style(ax)
    if not genes:
        ax.text(.5, .5, "No overlapping genes with matching chromosome labels",
                transform=ax.transAxes, ha="center", fontsize=theme.TICK_SIZE)
        return

    # Measure the actual label widths after constrained layout and colorbar sizing.
    fig = ax.figure
    fig.draw_without_rendering()
    bp_per_pixel = (high - low) / ax.bbox.width
    intervals = []
    tracks = []
    for gene in genes:
        start, end = max(low, gene["start"]), min(high, gene["end"])
        center = (start + end) / 2
        label = ax.text(center / 1e6, 0, gene["gene_name"], ha="center", va="bottom",
                        fontsize=theme.GENE_SIZE, family=theme.FONT, parse_math=False)
        label.set_in_layout(False)
        half = (label.get_window_extent().width * .53 + 3) * bp_per_pixel
        anchor = min(max(center, low + half), high - half) if 2 * half < high - low else (low + high) / 2
        intervals.append((min(start, anchor - half), max(end, anchor + half)))
        tracks.append((start, end, anchor, label))

    rows = pack_intervals(intervals)
    height = max(1.2, .36 * (max(rows) + 1))
    fig.set_figheight(5 + height)
    ax.get_gridspec().set_height_ratios([4, height])
    ax.set_ylim(-.25, max(rows) + .85)
    for row, (start, end, anchor, label) in zip(rows, tracks):
        ax.plot([start / 1e6, end / 1e6], [row, row], color=theme.PRIMARY_TEAL,
                linewidth=3, solid_capstyle="round")
        label.set_position((anchor / 1e6, row + .15))


def plot_region(args):
    region, ld, chrom, low, high = read_region(args)
    genes = []
    if args.annotation:
        genes = [gene for gene in read_genes(args.annotation).get(chrom, [])
                 if gene["end"] >= low and gene["start"] <= high]
    fig, axes = plt.subplots(2 if args.annotation else 1, 1, sharex=True,
                             figsize=(10, 7 if args.annotation else 5),
                             squeeze=False, layout="constrained")
    try:
        ax = axes[0, 0]
        heights = dict(zip(region, theme.p_heights((row[2] for row in region.values()), args.threshold)))
        for known in (False, True):
            points = [(snp, row) for snp, row in region.items() if (snp in ld) == known]
            if not points:
                continue
            x = [row[1] / 1e6 for _, row in points]
            y = [heights[snp] for snp, _ in points]
            if known:
                dots = ax.scatter(x, y, c=[ld[snp] for snp, _ in points],
                                  vmin=0, vmax=1, cmap="viridis", s=30)
                fig.colorbar(dots, ax=ax, label="r² with " + args.lead)
            else:
                ax.scatter(x, y, color=theme.MISSING_GRAY, s=25, label="LD unavailable")
                ax.legend()
        lead = region[args.lead]
        zeros = [snp for snp, row in region.items() if not row[2]]
        if zeros:
            ax.scatter([region[s][1]/1e6 for s in zeros], [heights[s] for s in zeros],
                       marker="^", facecolors="none", edgecolors="black", s=72)
        lead_y = heights[args.lead]
        ax.scatter([lead[1]/1e6], [lead_y], marker="*", s=150, facecolors="none", edgecolors="black")
        ax.axhline(-math.log10(args.threshold), color=theme.THRESHOLD_RED, linestyle="--")
        ax.set(ylabel="-log10(P)", title=args.title or args.lead,
               xlim=(low/1e6, high/1e6))
        theme.apply_publication_style(ax, grid=True)
        axes[-1, 0].set_xlabel(f"Chromosome {chrom} position (Mb)")
        fig.supxlabel(f"Assembly: {args.build}. LD source must match the study panel. "
                      "Zero P: triangles above scale, magnitude unknown.", fontsize=theme.TICK_SIZE)
        if args.annotation:
            _draw_genes(axes[1, 0], genes, low, high)
        return fig
    except Exception:
        plt.close(fig)
        raise
