"""Regional association plot colored by lead-SNP LD from a PLINK .ld table."""
import math

import matplotlib.pyplot as plt

from gwas import association_header, additive_records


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


def plot_region(args):
    region, ld, chrom, low, high = read_region(args)
    genes = []
    if args.annotation:
        from annotate import read_genes
        genes = [gene for gene in read_genes(args.annotation).get(chrom, [])
                 if gene["end"] >= low and gene["start"] <= high]
    fig, axes = plt.subplots(2 if args.annotation else 1, 1, sharex=True,
                             figsize=(10, 7 if args.annotation else 5),
                             squeeze=False, layout="constrained")
    try:
        ax = axes[0, 0]
        for known in (False, True):
            points = [(snp, row) for snp, row in region.items() if (snp in ld) == known]
            if not points:
                continue
            x = [row[1] / 1e6 for _, row in points]
            y = [-float(row[2].log10()) if row[2] else -math.log10(5e-324)
                 for _, row in points]
            if known:
                dots = ax.scatter(x, y, c=[ld[snp] for snp, _ in points],
                                  vmin=0, vmax=1, cmap="viridis", s=30)
                fig.colorbar(dots, ax=ax, label="r² with " + args.lead)
            else:
                ax.scatter(x, y, color="#aaaaaa", s=25, label="LD unavailable")
                ax.legend()
        lead = region[args.lead]
        lead_y = -float(lead[2].log10()) if lead[2] else -math.log10(5e-324)
        ax.scatter([lead[1]/1e6], [lead_y], marker="*", s=150, facecolors="none", edgecolors="black")
        ax.axhline(-math.log10(args.threshold), color="#9b3b39", linestyle="--")
        ax.set(ylabel="-log10(P)", title=args.title or args.lead,
               xlim=(low/1e6, high/1e6))
        if args.annotation:
            gene_ax = axes[1, 0]
            for index, gene in enumerate(genes):
                start, end = max(low, gene["start"])/1e6, min(high, gene["end"])/1e6
                gene_ax.plot([start, end], [index, index], color="#11766e", linewidth=3)
                gene_ax.text((start+end)/2, index+.15, gene["gene_name"], fontsize=8, ha="center")
            gene_ax.set(yticks=[], ylabel="Genes", ylim=(-1, max(1, len(genes))))
            if not genes:
                gene_ax.text(.5, .5, "No overlapping genes with matching chromosome labels",
                             transform=gene_ax.transAxes, ha="center", fontsize=9)
        axes[-1, 0].set_xlabel(f"Chromosome {chrom} position (Mb)")
        fig.supxlabel(f"Assembly: {args.build}. LD source must match the study panel. "
                      "Zero P values capped at the floating-point limit.", fontsize=9)
        return fig
    except Exception:
        plt.close(fig)
        raise
