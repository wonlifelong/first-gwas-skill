"""Optional plot types for the common GWAS plot CLI."""
import math

import numpy as np

from plot_data import read_table


def ld(args, ax, out):
    pairs = {}
    positions = {}
    rows = []
    for _, row in read_table(args.input):
        if row["CHR_A"] != args.chromosome or row["CHR_B"] != args.chromosome:
            continue
        a, b = row["SNP_A"], row["SNP_B"]
        pa, pb = int(row["BP_A"]), int(row["BP_B"])
        for name, pos in ((a, pa), (b, pb)):
            if name in positions and positions[name] != pos:
                raise ValueError(f"Duplicate identifier with inconsistent position: {name}")
            positions[name] = pos
        value = row[args.metric]
        if value.upper() in {"NA", "NAN", "."}:
            continue
        value = float(value)
        if not 0 <= value <= 1:
            raise ValueError("LD values must be between 0 and 1")
        key = tuple(sorted((a, b)))
        if key in pairs and not math.isclose(value, pairs[key]):
            raise ValueError(f"Conflicting LD pair {key}")
        pairs[key] = value
    if args.candidate:
        if args.center is not None:
            raise ValueError("Choose --candidate or --center")
        args.center = positions[args.candidate]
    if args.center is not None and args.window is None:
        raise ValueError("A candidate or center requires --window in bp")
    if args.window is not None and (args.center is None or args.window < 0):
        raise ValueError("--window needs a center and a nonnegative radius")
    names = sorted((name for name, pos in positions.items() if args.center is None
                    or abs(pos - args.center) <= args.window), key=lambda name: (positions[name], name))
    if not 2 <= len(names) <= 1000:
        raise ValueError("Select a region containing 2–1000 variants")
    matrix = np.full((len(names), len(names)), np.nan)
    for i, a in enumerate(names):
        for j, b in enumerate(names[:i]):
            value = pairs.get(tuple(sorted((a, b))))
            if value is not None:
                matrix[i, j] = value
            rows.append(dict(snp_a=a, bp_a=positions[a], snp_b=b, bp_b=positions[b], value=value))
    if not np.isfinite(matrix).any():
        raise ValueError("No observed LD pairs in region")
    image = ax.imshow(matrix, vmin=0, vmax=1, cmap="viridis", interpolation="nearest")
    step = max(1, math.ceil(len(names)/13))
    ticks = list(range(0, len(names), step))
    ax.set_xticks(ticks, [names[i] for i in ticks], rotation=90)
    ax.set_yticks(ticks, [names[i] for i in ticks])
    ax.figure.colorbar(image, ax=ax, label="r²" if args.metric == "R2" else "|D′|")
    out.table("data", rows)


def differential(args, ax, out):
    if not 0 < args.cutoff <= 1 or not math.isfinite(args.fold) or args.fold < 0:
        raise ValueError("Cutoff must be in (0,1] and fold threshold must be nonnegative")
    rows, excluded = [], []
    identifiers = set()
    for number, row in read_table(args.input):
        try:
            effect = float(row[args.effect])
            p = float(row[args.p_column])
            if not math.isfinite(effect) or not 0 <= p <= 1:
                raise ValueError("invalid effect or P")
            average = float(row[args.mean]) if args.kind == "ma" else None
            if average is not None and not math.isfinite(average):
                raise ValueError("invalid mean")
        except ValueError as error:
            excluded.append(dict(line=number, gene=row[args.gene], reason=str(error)))
            continue
        identifier = row[args.gene]
        if not identifier or identifier in identifiers:
            raise ValueError(f"Missing or duplicate tested gene identifier at line {number}")
        identifiers.add(identifier)
        category = "other"
        if p <= args.cutoff and abs(effect) >= args.fold and effect:
            category = "up" if effect > 0 else "down"
        rows.append(dict(gene=row[args.gene], effect=effect, p=p, mean=average, category=category,
                         y=-math.log10(p) if p else None))
    if not rows:
        raise ValueError("No usable differential-expression rows")
    ceiling = max(300, max((row["y"] for row in rows if row["y"] is not None), default=0))
    for row in rows:
        if row["y"] is None:
            row["y"] = ceiling
            row["zero_censored"] = True
        else:
            row["zero_censored"] = False
    out.table("data", rows)
    out.table("excluded", excluded, ["line", "gene", "reason"])
    categories = ["other", "up", "down"]
    if args.kind == "de-count":
        ax.bar(categories, [sum(row["category"] == key for row in rows) for key in categories],
               color=[args.colors[i % len(args.colors)] for i in range(3)])
        ax.set_ylabel("Genes")
        return
    x, y = ("effect", "y") if args.kind == "volcano" else ("mean", "effect")
    for i, category in enumerate(categories):
        subset = [row for row in rows if row["category"] == category]
        ax.scatter([row[x] for row in subset], [row[y] for row in subset], s=args.size,
                   alpha=args.alpha, color=args.colors[i % len(args.colors)], label=category)
    for row in rows:
        if row["gene"] in args.label:
            ax.annotate(row["gene"], (row[x], row[y]), fontsize=8)
    if args.kind == "volcano":
        ax.axhline(-math.log10(args.cutoff), color="0.5", ls="--", lw=args.linewidth)
        for edge in {-args.fold, args.fold}:
            ax.axvline(edge, color="0.5", ls="--", lw=args.linewidth)
        ax.set(xlabel="log₂ fold change", ylabel=f"−log₁₀({args.p_column})")
    else:
        ax.axhline(0, color="0.5", lw=args.linewidth)
        ax.set(xlabel=args.mean, ylabel="log₂ fold change")
    ax.legend()


def heatmap(args, ax, out):
    data = [row for _, row in read_table(args.input)]
    if not data:
        raise ValueError("Empty expression matrix")
    samples = [name for name in data[0] if name != args.gene]
    genes = [row[args.gene] for row in data]
    if not samples or len(set(genes)) != len(genes):
        raise ValueError("Expected unique genes and at least one sample column")
    matrix = np.array([[float(row[s]) for s in samples] for row in data])
    if not np.isfinite(matrix).all():
        raise ValueError("Heatmap requires finite expression values")
    if args.zscore:
        spread = matrix.std(axis=1, keepdims=True)
        matrix = np.divide(matrix - matrix.mean(axis=1, keepdims=True), spread,
                           out=np.zeros_like(matrix), where=spread > 0)
        out.meta["constant_rows"] = int(np.count_nonzero(spread == 0))
    image = ax.imshow(matrix, aspect="auto", cmap="coolwarm", interpolation="nearest")
    ax.set_xticks(range(len(samples)), samples, rotation=90)
    step = max(1, len(genes)//30)
    ax.set_yticks(range(0, len(genes), step), genes[::step])
    ax.figure.colorbar(image, ax=ax, label="Row z-score" if args.zscore else "Expression")
    out.table("data", [dict(gene=gene, **dict(zip(samples, row))) for gene, row in zip(genes, matrix)])


def enrichment(args, ax, out):
    rows = sorted((row for _, row in read_table(args.input)), key=lambda row: float(row["fdr"]))[:args.top]
    if not rows:
        raise ValueError("No enrichment terms")
    labels = [row["term"] for row in rows]
    score = [-math.log10(max(float(row["fdr"]), 1e-300)) for row in rows]
    overlap = [int(row["overlap"]) for row in rows]
    if args.style == "bubble":
        ax.scatter(score, range(len(rows)), s=[count*args.size for count in overlap],
                   color=args.colors[0], alpha=args.alpha)
    else:
        ax.barh(range(len(rows)), score, color=args.colors[0])
    ax.set_yticks(range(len(rows)), labels)
    ax.invert_yaxis()
    ax.set_xlabel("−log₁₀(BH-adjusted P)")
    out.table("data", rows)


def register(common, plots):
    sub = plots.add_parser("ld", parents=[common])
    sub.add_argument("--chromosome", required=True)
    sub.add_argument("--metric", required=True, choices=["R2", "DP", "DPRIME"])
    sub.add_argument("--candidate")
    sub.add_argument("--center", type=int)
    sub.add_argument("--window", type=int)
    sub.set_defaults(draw=ld)
    for name in ("volcano", "ma", "de-count"):
        sub = plots.add_parser(name, parents=[common])
        sub.add_argument("--gene", default="gene")
        sub.add_argument("--effect", default="log2FoldChange")
        sub.add_argument("--p-column", default="padj")
        sub.add_argument("--mean", default="baseMean")
        sub.add_argument("--cutoff", type=float, default=.05)
        sub.add_argument("--fold", type=float, default=1)
        sub.add_argument("--label", nargs="*", default=[])
        sub.set_defaults(draw=differential)
    sub = plots.add_parser("expression", parents=[common])
    sub.add_argument("--gene", default="gene")
    sub.add_argument("--zscore", action="store_true")
    sub.set_defaults(draw=heatmap)
    sub = plots.add_parser("enrichment", parents=[common])
    sub.add_argument("--top", type=int, default=15)
    sub.add_argument("--style", choices=["bubble", "bar"], default="bubble")
    sub.set_defaults(draw=enrichment)
