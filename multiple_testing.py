"""Bonferroni and BH corrections over valid ADD tests from one analysis."""
import csv
from decimal import Decimal, localcontext
from pathlib import Path


def adjust(source, output, alpha=.05):
    from gwas import association_header, additive_records
    alpha = Decimal(str(alpha))
    if not alpha.is_finite() or not 0 < alpha < 1:
        raise ValueError("Alpha must be between 0 and 1")
    output = Path(output)
    if output.exists() or output.is_symlink():
        raise ValueError("Adjusted output already exists")
    with Path(source).open(encoding="utf-8-sig") as stream:
        header = association_header(stream)
        records = list(additive_records(stream, header, exact=True))
    added = ["P_BONFERRONI", "P_BH"]
    if set(added).intersection(header):
        raise ValueError("Input already contains correction columns")
    valid = sorted((p, i) for i, (_, p) in enumerate(records) if p is not None)
    count = len(valid)
    if not count:
        raise ValueError("No valid ADD tests for multiple testing")
    corrections = {}
    with localcontext() as context:
        context.prec = 50
        previous = Decimal(1)
        for rank in range(count, 0, -1):
            p, index = valid[rank-1]
            previous = min(previous, p * count / rank)
            corrections[index] = (min(Decimal(1), p * count), previous)
        cutoff = str(alpha / count)
    with output.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow([*header, *added])
        for index, (row, _) in enumerate(records):
            writer.writerow([*[row[field] for field in header],
                             *map(str, corrections.get(index, ("NA", "NA")))])
    return dict(valid_tests=count, missing_tests=len(records)-count, alpha=str(alpha),
                bonferroni_raw_threshold=cutoff,
                bonferroni_hits=sum(b <= alpha for b, _ in corrections.values()),
                bh_hits=sum(q <= alpha for _, q in corrections.values()),
                family="Valid ADD tests in this analysis; excludes missing P values",
                output=str(output.resolve()))
