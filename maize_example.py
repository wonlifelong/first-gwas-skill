"""Prepare a public maize example from the two GAPIT teaching files."""
import argparse
import csv
from pathlib import Path
import numpy as np


def prepare(traits, hapmap, dest):
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(f"Output path already exists: {dest}")
    heights = {}
    with traits.open(encoding="utf-8-sig") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        header = table.fieldnames or []
        if len(set(header)) != len(header) or not {"Taxa", "EarHT"}.issubset(header):
            raise ValueError("Trait table needs unique column names including Taxa and EarHT")
        for number, row in enumerate(table, 2):
            if None in row or None in row.values():
                raise ValueError(f"Invalid trait row at line {number}")
            sample = row["Taxa"].strip()
            if not sample or sample in heights:
                raise ValueError(f"Empty or duplicate trait sample at line {number}")
            token = row["EarHT"].strip()
            value = np.nan if token.upper() in {"", "NA", "NAN", "."} else float(token)
            if np.isinf(value):
                raise ValueError(f"Infinite trait value at line {number}")
            heights[sample] = value
    with hapmap.open(encoding="utf-8-sig") as stream:
        reader = csv.reader(stream,delimiter="\t")
        header = next(reader, [])
        ids = [sample.strip() for sample in header[11:]]
        if not ids or any(not sample for sample in ids) or len(ids) != len(set(ids)):
            raise ValueError("HapMap needs unique nonempty sample IDs after its 11 metadata columns")
        samples = [i for i,s in enumerate(ids) if np.isfinite(heights.get(s,np.nan))]
        if len(samples) < 3:
            raise ValueError("At least three matched samples with finite EarHT are required")
        candidates, markers = {}, []
        seen = set()
        for number, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError(f"Invalid HapMap row at line {number}")
            if not row[0] or row[0] in seen:
                raise ValueError(f"Empty or duplicate marker ID at line {number}")
            seen.add(row[0])
            alleles = row[1].split("/")
            if len(alleles)!=2 or any(a not in "ACGT" or len(a)!=1 for a in alleles):
                continue
            calls = [row[i+11] for i in samples]
            dosage = np.array([v.count(alleles[1]) if len(v)==2 and set(v)<=set(alleles) else np.nan for v in calls])
            if np.isfinite(dosage).mean()<.9 or np.nanstd(dosage)<.25:
                continue
            if row[2]=="1" and len(candidates)<3:
                candidates[row[0]]=dosage
            elif row[2]!="1":
                markers.append((np.nan_to_num(dosage-np.nanmean(dosage))/np.nanstd(dosage)))
    if not markers or len(candidates)!=3:
        raise ValueError("Insufficient usable markers")
    z=np.array(markers)
    _, vectors=np.linalg.eigh(z.T@z)
    pc=vectors[:,-1]
    pc*=np.sign(pc[np.argmax(abs(pc))])
    groups=np.digitize(pc,np.quantile(pc,[1/3,2/3]))
    with dest.open("x", newline="", encoding="utf-8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["sample_id","group","trait",*candidates])
        for j,i in enumerate(samples):
            writer.writerow([ids[i],f"PC1_{groups[j]+1}",heights[ids[i]],*(v[j] for v in candidates.values())])
    print(len(samples),len(markers),list(candidates))

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for key in ["traits","hapmap","output"]:
        parser.add_argument(key,type=Path)
    args=parser.parse_args()
    try:
        prepare(args.traits,args.hapmap,args.output)
    except (ValueError, OSError, csv.Error) as error:
        parser.exit(1, f"Error: {error}\n")
