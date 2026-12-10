#!/usr/bin/env bash
set -euo pipefail
# Run from any directory. Requires Bash, Python 3.8+, PLINK 1.9, NumPy and Matplotlib.
repo="$(cd "$(dirname "$0")/.." && pwd)"
python="${PYTHON:-python3}"
plink="${PLINK:-plink}"
out="${1:?Usage: bash examples/plant_diploid.sh NEW_OUTPUT_DIRECTORY}"
version="$("$plink" --version)"
[[ "$version" == *"PLINK v1.9"* ]] || { echo "PLINK 1.9 required" >&2; exit 2; }
"$python" -c 'import sys, numpy, matplotlib; assert sys.version_info >= (3, 8)'
mkdir -- "$out"
cd -- "$out"
printf '%s\n' "$version" > versions.txt
"$python" -c 'import sys,numpy,matplotlib; print(sys.version); print(numpy.__version__, matplotlib.__version__)' >> versions.txt
# Ten nuclear chromosomes, with a maize-like count; synthetic coordinates and biology.
chr=(--chr-set 10 no-x no-y no-xy no-mt)
run_plink() { "$plink" "${chr[@]}" --allow-no-sex --threads 1 "$@"; }
"$python" - <<'PY'
import random
r = random.Random(251)
n = 120
ids = ['S%03d' % i for i in range(n)]
with open('synthetic.vcf', 'w') as f:
    f.write('##fileformat=VCFv4.2\n##reference=synthetic-only\n')
    for chrom in range(1, 11):
        f.write('##contig=<ID=%d,length=1000000>\n' % chrom)
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(ids)+'\n')
    for chrom in range(1, 11):
        for j in range(100):
            p = r.uniform(.15, .45)
            calls = [str(int(r.random()<p))+'/'+str(int(r.random()<p)) for _ in ids]
            f.write('%d\t%d\ts%d_%d\tA\tG\t.\tPASS\t.\tGT\t%s\n' %
                    (chrom, (j+1)*1000, chrom, j, '\t'.join(calls)))
with open('traits.tsv', 'w') as f:
    f.write('FID\tIID\theight\n')
    for sample in reversed(ids):
        f.write('%s\t%s\t%.8f\n' % (sample, sample, 100+r.gauss(0, 10)))
PY
run_plink --vcf synthetic.vcf --double-id --biallelic-only strict --snps-only just-acgt --make-bed --out raw
"$python" "$repo/plant_preflight.py" --bfile raw --species synthetic-maize-like --reference synthetic-only --ploidy 2 --chr-count 10 --pheno traits.tsv --trait height --json > preflight.json
run_plink --bfile raw --missing --out missing
run_plink --bfile raw --geno .02 --mind .02 --maf .05 --make-bed --out qc
run_plink --bfile qc --missing --out qc_missing
run_plink --bfile qc --indep-pairwise 50 5 .2 --out ld
[[ -s ld.prune.in ]]
run_plink --bfile qc --extract ld.prune.in --pca 3 header tabs --out pcs
"$python" "$repo/audit.py" inputs --bfile qc --pheno traits.tsv --trait height --model linear --covar pcs.eigenvec --covar-cols PC1 PC2 PC3 > covariate_audit.json
"$python" "$repo/plot.py" pca --input pcs.eigenvec --out pca.png
printf '%s\n' 'Review preflight.json, covariate_audit.json, missingness logs and PCA.' 'Read docs/PLANT_GWAS.md model review. Type RUN_LINEAR to approve this synthetic analysis.'
if ! read -r approval; then
    echo "Stopped before association: no model approval"
    exit 3
fi
approval="${approval%$'\r'}"
[[ "$approval" == RUN_LINEAR ]] || { echo 'Stopped before association'; exit 3; }
run_plink --bfile qc --pheno traits.tsv --pheno-name height --covar pcs.eigenvec --covar-name PC1 PC2 PC3 --linear hide-covar --out height
# Prespecified family: all QC markers for this one synthetic phenotype.
threshold="$("$python" -c 'from pathlib import Path; n=sum(bool(x.strip()) for x in Path("qc.bim").read_text().splitlines()); assert n>0; print(.05/n)')"
printf '%s\n' "$threshold" > threshold.txt
"$python" "$repo/audit.py" results height.assoc.linear --threshold "$threshold" > results.json
"$python" "$repo/plot.py" manhattan --input height.assoc.linear --threshold "$threshold" --out manhattan.png
"$python" "$repo/plot.py" qq --input height.assoc.linear --out qq.png
