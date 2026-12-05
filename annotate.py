"""Map variants to annotated genes or run offline GO/KEGG over-representation."""
import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
import csv
import json
from pathlib import Path
import re

import scipy
from urllib.parse import unquote

from scipy.stats import hypergeom

from plot_data import ranks, read_table


def map_genes(args):
    positions = defaultdict(list)
    for line, row in read_table(args.variants):
        position = int(row[args.pos])
        if position < 1:
            raise ValueError(f"Expected 1-based coordinate at line {line}")
        positions[row[args.chrom]].append((position, row[args.snp], line))
    if not positions:
        raise ValueError("No candidate variants")
    coordinates = {}
    for chrom, entries in positions.items():
        entries.sort()
        coordinates[chrom] = [entry[0] for entry in entries]
    genes = 0
    hits = []
    seen = set()
    with args.annotation.open(encoding="utf-8-sig") as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            row = line.rstrip("\r\n").split("\t")
            if len(row) != 9:
                raise ValueError(f"Annotation line {number} does not contain nine fields")
            if row[2] != "gene":
                continue
            genes += 1
            chrom, attributes = row[0], row[8]
            if chrom not in positions:
                continue
            start, end = int(row[3]), int(row[4])
            if not 1 <= start <= end:
                raise ValueError(f"Invalid gene interval at line {number}")
            identifier = re.search(r'(?:^|;)\s*gene_id\s+"([^"]+)"', attributes)
            if not identifier:
                identifier = re.search(r"(?:^|;)ID=([^;]+)", attributes)
            if not identifier:
                raise ValueError(f"Gene identifier missing at line {number}")
            gene = unquote(identifier.group(1))
            lo = bisect_left(coordinates[chrom], start - args.window)
            hi = bisect_right(coordinates[chrom], end + args.window)
            for position, snp, line_no in positions[chrom][lo:hi]:
                seen.add(line_no)
                hits.append(dict(chrom=chrom, snp=snp, pos=position, gene=gene, start=start, end=end,
                                 distance=max(start-position, position-end, 0)))
    if not genes:
        raise ValueError("No gene features found in annotation")
    for chrom, entries in positions.items():
        for pos, snp, number in entries:
            if number not in seen:
                hits.append(dict(chrom=chrom, snp=snp, pos=pos, gene="", start="", end="", distance=""))
    return hits, {"mapped_variants": len(seen), "annotation_gene_records": genes}


def gene_list(path):
    values = {line.strip() for line in path.read_text(encoding="utf-8-sig").splitlines() if line.strip()}
    if not values or any(len(value.split()) != 1 for value in values):
        raise ValueError(f"{path}: expected one gene identifier per line")
    return values


def enrich(args):
    query = gene_list(args.genes)
    background = gene_list(args.background)
    if query - background:
        raise ValueError(f"{len(query-background)} query genes absent from the background; align gene IDs")
    mappings = defaultdict(set)
    for _, row in read_table(args.terms):
        if row["namespace"] == args.namespace and row["gene"] in background and row["term"]:
            mappings[row["term"]].add(row["gene"])
    if not mappings or not query.intersection(set().union(*mappings.values())):
        raise ValueError("No matching gene–term annotations for this background and query")
    rows = []
    for term, genes in sorted(mappings.items()):
        overlap = query & genes
        probability = float(hypergeom.sf(len(overlap)-1, len(background), len(genes), len(query)))
        rows.append(dict(term=term, namespace=args.namespace, overlap=len(overlap), term_size=len(genes),
                         query_size=len(query), background_size=len(background), p=probability,
                         genes=";".join(sorted(overlap))))
    for row, adjusted in zip(rows, ranks([row["p"] for row in rows])):
        row["fdr"] = float(adjusted)
    return sorted(rows, key=lambda row: (row["fdr"], row["p"], row["term"])), {"tested_terms": len(rows)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="mode", required=True)
    mapping = subs.add_parser("map")
    mapping.add_argument("--variants", type=Path, required=True)
    mapping.add_argument("--annotation", type=Path, required=True)
    mapping.add_argument("--window", type=int, required=True)
    for field, default in (("chrom", "CHR"), ("snp", "SNP"), ("pos", "BP")):
        mapping.add_argument("--" + field, default=default)
    mapping.set_defaults(handler=map_genes)
    over = subs.add_parser("enrich")
    for flag in ("genes", "background", "terms"):
        over.add_argument("--" + flag, type=Path, required=True)
    over.add_argument("--namespace", choices=["GO", "KEGG"], required=True)
    over.set_defaults(handler=enrich)
    for sub in (mapping, over):
        sub.add_argument("--out", type=Path, required=True, help="New output directory")
        sub.add_argument("--species", required=True)
        sub.add_argument("--build", required=True, help="Reference assembly or annotation release")
    args = parser.parse_args()
    if getattr(args, "window", 0) < 0:
        parser.error("Window must be nonnegative")
    try:
        rows, metadata = args.handler(args)
        args.out.mkdir(parents=True)
        with (args.out / "results.tsv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        config = {key: value for key, value in vars(args).items() if key != "handler"}
        (args.out / "run.json").write_text(json.dumps(dict(status="success", scipy=scipy.__version__, parameters=config, **metadata),
                                                     default=str, ensure_ascii=False, indent=2), encoding="utf-8")
    except (ValueError, OSError, KeyError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
