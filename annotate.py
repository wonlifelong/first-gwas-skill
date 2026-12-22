"""Distance-cluster significant PLINK/GEMMA SNPs and annotate local gene intervals."""
from decimal import Decimal
import argparse
import csv
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

from io_utils import association_header, additive_records


def read_genes(path):
    genes = {}
    with path.open(encoding="utf-8-sig") as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Annotation line {number}: expected nine columns")
            chrom, _, feature, start, end, _, strand, _, attributes = fields
            start, end = int(start), int(end)
            if not 1 <= start <= end or strand not in {"+", "-", ".", "?"}:
                raise ValueError(f"Annotation line {number}: invalid interval or strand")
            # GTF gene_id allows aggregation of exon/transcript-only annotations.
            gtf = re.search(r'(?:^|;)\s*gene_id\s+"([^"]+)"', attributes)
            if gtf:
                identifier = gtf.group(1)
                label = re.search(r'(?:^|;)\s*gene_name\s+"([^"]+)"', attributes)
                name = label.group(1) if label else identifier
            else:
                if feature != "gene":
                    continue
                pairs = dict(item.split("=", 1) for item in attributes.split(";") if "=" in item)
                if not pairs.get("ID"):
                    raise ValueError(f"Annotation line {number}: gene has no ID")
                identifier = unquote(pairs["ID"])
                name = unquote(pairs.get("Name", identifier))
            key = (chrom, identifier)
            if key in genes:
                old = genes[key]
                if old["gene_name"] == identifier and name != identifier:
                    old["gene_name"] = name
                if old["strand"] != strand:
                    raise ValueError(f"Conflicting strands for gene {identifier}")
                old["start"], old["end"] = min(old["start"], start), max(old["end"], end)
            else:
                genes[key] = dict(chrom=chrom, gene_id=identifier, gene_name=name,
                                  start=start, end=end, strand=strand)
    if not genes:
        raise ValueError("No gene intervals found (GFF3 gene/ID or GTF gene_id required)")
    result = defaultdict(list)
    for gene in genes.values():
        result[gene["chrom"]].append(gene)
    return result


def lead_regions(path, threshold, window):
    if not 0 < threshold <= 1 or window < 0:
        raise ValueError("Positive P threshold <= 1 and nonnegative window required")
    significant = defaultdict(list)
    seen = set()
    with path.open(encoding="utf-8-sig") as stream:
        header = association_header(stream)
        if not {"CHR", "BP", "SNP"}.issubset(header):
            raise ValueError("Annotation needs CHR, BP and SNP columns")
        for row, p in additive_records(stream, header, exact=True):
            if int(row["BP"]) < 1:
                raise ValueError("Annotation uses 1-based positive coordinates")
            if row["SNP"] in seen:
                raise ValueError("SNP IDs must be unique for lead selection")
            seen.add(row["SNP"])
            if p is not None and p < Decimal(str(threshold)):
                significant[row["CHR"]].append(dict(snp=row["SNP"], bp=int(row["BP"]), p=p))
    regions = []
    for chrom, rows in sorted(significant.items()):
        rows.sort(key=lambda r: (r["bp"], r["snp"]))
        blocks = []
        for row in rows:
            if not blocks or row["bp"]-blocks[-1][-1]["bp"] > window:
                blocks.append([])
            blocks[-1].append(row)
        for block in blocks:
            lead = min(block, key=lambda r: (r["p"], r["bp"], r["snp"]))
            for member in block:
                value = member["p"]
                member["p"] = str(value) if value and float(value) == 0 else float(value)
            regions.append(dict(chrom=chrom, lead=lead, start=block[0]["bp"],
                                end=block[-1]["bp"], members=block))
    return regions


def candidates(regions, genes, flank):
    if flank < 0:
        raise ValueError("Flank must be nonnegative")
    output = []
    for index, region in enumerate(regions, 1):
        lead = region["lead"]
        common = dict(region=index, CHR=region["chrom"], lead_snp=lead["snp"],
                      lead_bp=lead["bp"], lead_p=lead["p"], region_start=region["start"],
                      region_end=region["end"], member_count=len(region["members"]))
        local = genes.get(region["chrom"], [])
        distances = [max(g["start"]-lead["bp"], lead["bp"]-g["end"], 0) for g in local]
        nearest = min(distances) if distances else None
        if not local:
            output.append(dict(common, gene_id="", gene_name="", start="", end="", strand="",
                               relation="unannotated_chromosome", distance_bp="",
                               within_flank=False, nearest=False))
        for gene, distance in zip(local, distances):
            if distance > flank and distance != nearest:
                continue
            if distance == 0:
                relation = "genic"
            elif gene["strand"] not in {"+", "-"}:
                relation = "intergenic_unknown_strand"
            else:
                upstream = (lead["bp"] < gene["start"]) == (gene["strand"] == "+")
                relation = "upstream" if upstream else "downstream"
            output.append(dict(common, **{k: v for k, v in gene.items() if k != "chrom"},
                               relation=relation, distance_bp=distance, within_flank=distance <= flank,
                               nearest=distance == nearest))
    return output


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--annotation", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--threshold", type=float, required=True)
    parser.add_argument("--window-bp", type=int, default=250000)
    parser.add_argument("--flank-bp", type=int, default=20000)
    parser.add_argument("--build", required=True, help="User-declared matching genome assembly")
    args = parser.parse_args()
    try:
        if args.out.exists() or args.out.is_symlink():
            raise ValueError("Output already exists")
        if args.flank_bp < 0:
            raise ValueError("Flank must be nonnegative")
        hashes = {"association": sha256(args.input), "annotation": sha256(args.annotation)}
        regions = lead_regions(args.input, args.threshold, args.window_bp)
        genes = read_genes(args.annotation)
        rows = candidates(regions, genes, args.flank_bp)
        if hashes != {"association": sha256(args.input), "annotation": sha256(args.annotation)}:
            raise ValueError("Input changed during annotation")
        args.out.mkdir(parents=True)
        columns = ["region", "CHR", "lead_snp", "lead_bp", "lead_p", "region_start", "region_end",
                   "member_count", "gene_id", "gene_name", "start", "end", "strand", "relation",
                   "distance_bp", "within_flank", "nearest"]
        with (args.out/"candidates.tsv").open("x", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, columns, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        with (args.out/"regions.json").open("x", encoding="utf-8") as stream:
            json.dump(regions, stream, indent=2, allow_nan=False)
        metadata = dict(status="success", region_count=len(regions), candidate_rows=len(rows),
                        build=args.build, threshold=args.threshold, window_bp=args.window_bp,
                        flank_bp=args.flank_bp, sha256=hashes,
                        method="Connected components of significant SNPs with adjacent gaps <= window; "
                        "lead=min(P, BP, SNP); physical separation does not establish LD independence",
                        coordinates="1-based inclusive; exact chromosome labels; no liftover",
                        interpretation="Proximity candidates, not causal or functional validation",
                        warnings=["Annotation has no matching chromosome for some leads"]
                        if any(r["relation"] == "unannotated_chromosome" for r in rows) else [])
        (args.out/"annotation.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    except (ValueError, OSError, KeyError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
