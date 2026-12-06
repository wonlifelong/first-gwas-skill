"""Prepare a public maize example from the two GAPIT teaching files."""
import argparse
import csv
from pathlib import Path
import numpy as np


def prepare(traits, hapmap, dest):
    with traits.open() as stream:
        heights = {r["Taxa"]:float(r["EarHT"]) for r in csv.DictReader(stream,delimiter="\t")}
    with hapmap.open() as stream:
        reader = csv.reader(stream,delimiter="\t")
        ids = next(reader)[11:]
        samples = [i for i,s in enumerate(ids) if np.isfinite(heights.get(s,np.nan))]
        candidates, markers = {}, []
        for row in reader:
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
    with dest.open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["sample_id","group","trait",*candidates])
        for j,i in enumerate(samples):
            writer.writerow([ids[i],f"PC1_{groups[j]+1}",heights[ids[i]],*(v[j] for v in candidates.values())])
    print(len(samples),len(markers),list(candidates))

def main():
    parser=argparse.ArgumentParser()
    for key in ["traits","hapmap","output"]:
        parser.add_argument(key,type=Path)
    args=parser.parse_args()
    prepare(args.traits,args.hapmap,args.output)


if __name__ == "__main__":
    main()
