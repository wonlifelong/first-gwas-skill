"""Convert the GAPIT maize teaching panel to numeric diploid VCF plus EarHT TSV."""
import argparse
import csv
import math
from pathlib import Path


def convert(traits, hapmap, out):
    with traits.open(encoding="utf-8-sig", newline="") as stream:
        height = {}
        for row in csv.DictReader(stream, delimiter="\t"):
            try:
                value = float(row["EarHT"])
            except ValueError:
                continue
            if math.isfinite(value):
                if row["Taxa"] in height:
                    raise ValueError("Duplicate Taxa in traits")
                height[row["Taxa"]] = value
    with hapmap.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        samples = [(i, value) for i, value in enumerate(header[11:], 11) if value in height]
        if not samples or len(set(header[11:])) != len(header[11:]):
            raise ValueError("No matching sample IDs or duplicate HapMap IDs")
        records, seen = [], set()
        for row in reader:
            if len(row) != len(header):
                raise ValueError("HapMap row does not match header")
            name, pairs, chrom, pos = row[:4]
            alleles = pairs.split("/")
            if (len(set(alleles)) != 2 or any(base not in {"A","C","G","T"} for base in alleles)
                    or not chrom.isdigit() or not 1 <= int(chrom) <= 10):
                continue
            if name in seen:
                raise ValueError(f"Duplicate marker ID: {name}")
            seen.add(name)
            ref, alt = alleles
            enc = {ref*2: "0/0", alt*2: "1/1", ref+alt: "0/1", alt+ref: "0/1"}
            calls = [enc.get(row[index], "./.") for index, _ in samples]
            records.append((int(chrom), int(pos), name, ref, alt, calls))
    if not records:
        raise ValueError("No eligible markers")
    out.mkdir(parents=True)
    with (out/"maize.vcf").open("x", encoding="utf8", newline="\n") as stream:
        stream.write("##fileformat=VCFv4.2\n")
        stream.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        stream.write("\t".join(["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",
                                *(sample for _, sample in samples)]) + "\n")
        for chrom, pos, name, ref, alt, calls in sorted(records):
            stream.write("\t".join([str(chrom), str(pos), name, ref, alt, ".", "PASS", ".", "GT",
                                    *calls]) + "\n")
    with (out/"traits.tsv").open("x", encoding="utf8", newline="\n") as stream:
        stream.write("FID\tIID\tEarHT\n")
        for _, name in samples:
            stream.write(f"{name}\t{name}\t{height[name]}\n")
    return len(samples), len(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("traits", "hapmap", "out"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    samples, variants = convert(args.traits, args.hapmap, args.out)
    print(f"samples={samples} variants={variants}")
