#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
root="$(realpath -m "${1:-runs/smoke}")"
mkdir "$root"
python gwas.py --plink "${PLINK_BIN:-plink}" demo --model linear --out "$root/linear" --json > "$root/linear.json"
python gwas.py --plink "${PLINK_BIN:-plink}" demo --model logistic --out "$root/logistic" --json > "$root/logistic.json"
python plot.py manhattan "$root/linear/association.assoc.linear" --bonferroni .05 --fdr .05 --top 2 --out "$root/manhattan"
python plot.py qq "$root/linear/association.assoc.linear" --band --lambda-gc --out "$root/qq"
python plot.py pca "$root/linear/structure.eigenvec" --eigenval "$root/linear/structure.eigenval" --out "$root/pca"
python stress.py --input examples/demo.csv --out "$root/stress.json"
python plot.py forest "$root/stress.json" --locus allele_loss --out "$root/forest"
python plot.py sensitivity "$root/stress.json" --locus effect_shift --group B --out "$root/sensitivity"
python plot.py qc "$root/linear/counts.tsv" --metric variants --out "$root/qc"
python plot.py ld examples/region.ld --chromosome chr1 --metric R2 --candidate rs1 --window 300 --out "$root/ld"
python plot.py combine examples/panels.json --out "$root/combined"
python annotate.py map --variants examples/variants.tsv --annotation examples/genes.gff3 --species demo --build demo --window 10 --out "$root/mapping"
for namespace in GO KEGG; do
  python annotate.py enrich --genes examples/query.txt --background examples/background.txt --terms examples/terms.tsv --namespace "$namespace" --species demo --build demo --out "$root/$namespace"
  python plot.py enrichment "$root/$namespace/results.tsv" --out "$root/${namespace}-plot"
done
for style in volcano ma de-count; do
  python plot.py "$style" examples/de.tsv --out "$root/$style"
done
python plot.py expression examples/expression.tsv --zscore --out "$root/expression"
python report.py "$root/linear.json" "$root/manhattan/run.json" "$root/forest/run.json" --data-kind simulated --out "$root/report"
