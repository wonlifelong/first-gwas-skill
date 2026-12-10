## Agricultural GWAS configuration

Use the explicit agriculture profile for diploid plant data encoded as 0/1/2
allele counts. The legacy profile remains the default for existing commands.

For a species with ten diploid autosomes, run a quantitative-trait LMM with:

```bash
python gwas.py --plink plink1.9 run --profile agriculture --chr-set 10 --bfile crop --model linear --backend gemma --gemma gemma --pcs 5 --threshold 1e-6 --out crop-lmm --json
```

Set chromosome count, PCs and significance threshold for the study. The example
threshold is illustrative. The existing default threshold remains 5e-8.
This implementation uses diploid calls and does not model polyploid allele dosage.

The agriculture profile defaults to linear regression, disables HWE filtering
and keeps related samples. Select --backend gemma for the existing centered-K
mixed model. The PLINK backend uses PCs as fixed covariates and does not model
kinship. GEMMA uses genome-wide K; LOCO remains outside this implementation.

--chr-set N supplies no-x, no-y, no-xy and no-mt with the chromosome count at
every PLINK stage. Use --allow-extra-chr for additional contig names, and verify
consistent chromosome labels in downstream annotation. The agriculture profile
does not apply the legacy --autosome filter.

Both backends accept --geno, --mind and --maf. Defaults are .02, .02 and .05.
Use --hwe P to enable HWE filtering explicitly; --hwe 0 disables it.
The PLINK backend accepts --relatedness prune for the existing PI_HAT procedure.
GEMMA retains QC samples and rejects an explicit prune request.
Use --pheno traits.tsv --trait yield to select a phenotype by column name.
The table must contain FID and IID; samples are matched by both IDs and aligned
to genotype order. Duplicate IDs are rejected and unmatched samples become
missing. The selected phenotype is copied into the new output directory.
Without --pheno, FAM column six supplies the phenotype; -9 and NA are missing. Preflight checks
finite values, phenotype variation, binary classes when requested, and sample
count relative to PCs. The PLINK path repeats this check after QC.

LD pruning accepts --ld-window (variant count), --ld-step (variant count) and
--ld-r2. Defaults are 50, 5 and .2; choose them for the study's marker density
and LD structure. These settings feed both PCA workflows.

Slurm generation accepts and forwards the same profile, chromosome, QC and
relatedness flags. Generated scripts require the Linux programs on the cluster.

Reports include analysis_settings with the effective PLINK flags and kinship
choice. Association ranking, annotation lead selection and plots preserve
extremely small P values using decimal parsing. Audit and sensitivity JSON
encode a positive P value below floating-point range as a string; ordinary
P values remain numbers, and missing P values remain null.

CI installs PLINK and GEMMA and exercises a synthetic plant fixture with
chromosome 25, shuffled external phenotype IDs, and both analysis backends.
Study-specific validation on real plant data and cluster execution remain
necessary before interpreting research results.

## Covariates, multiple testing and regional LD

Add numeric covariates with --covar covariates.tsv --covar-cols batch_B age.
The table needs FID and IID. Encode categorical factors as k-1 indicator columns
with a declared reference category; numeric category codes are treated as
continuous values. Missing covariates (NA, dot, blank or -9) exclude a sample
before QC and PCA. The report records excluded counts, and covariates.keep.tsv
records retained IDs. Complete phenotype samples must support a full-rank
intercept + PCs + external covariates design with residual degrees of freedom.
Both PLINK and GEMMA align the combined matrix to retained genotype order.
The input tables are preserved. Slurm forwards the same flags.

Each run writes association.corrected.tsv with P_BONFERRONI and P_BH.
Corrections cover all valid additive tests in that analysis, including zero
P values and excluding missing tests. --alpha defaults to .05. Correction hits
use adjusted P <= alpha. The existing --threshold count uses raw P < threshold.
The report records the number of tests, missing tests, alpha and Bonferroni raw
cutoff. BH control depends on its statistical assumptions about the tests.
For an existing full association table:

```bash
python audit.py results association.assoc.linear --adjust-out corrected.tsv --alpha .05
```

Use all tests from one analysis; a top-hit subset gives a different testing
family. Corrections are per analysis, not pooled across multiple traits.

Generate lead-SNP r2 from the same retained panel used for association.
For a ten-chromosome diploid species, with rs123 as the lead:

```bash
plink1.9 --bfile crop-lmm/qc --chr-set 10 no-x no-y no-xy no-mt --r2 --ld-snp rs123 --ld-window 999999 --ld-window-kb 250 --ld-window-r2 0 --out lead-ld
python plot.py regional --input crop-lmm/association.assoc.txt --ld lead-ld.ld --lead rs123 --window-bp 250000 --annotation genes.gff3 --build assembly-v1 --threshold 1e-6 --out region.png
```

For the PLINK agriculture workflow use its retained prefix as the LD input.
For exact complete-case LD, restrict the panel to samples used by the
association model. PLINK LD uses founders; check pedigree coding when selecting
the LD panel. The regional plot checks SNP coordinates against the LD table and
shows unavailable r2 in gray. The lead is marked with a star. GFF/GTF gene
tracks are optional. Exact chromosome labels and matching genome assembly are
required; the tool does not infer chromosome aliases or perform liftover.
Source hashes, chosen region and declared assembly are saved in the figure
sidecar. A physical window and LD colors do not establish causal variants.

# First GWAS Skill — English guide

[中文使用指南](QUICKSTART.md) · [Repository overview](README.md) · [English](README_EN.md)

A local command-line toolkit for defensive GWAS input audits, PLINK 1.9 analysis,
candidate sensitivity checks and reproducible figures. This guide describes the
implemented workflow, based on main `616f3cb` with the CLI fixes and optional
phenotype, GEMMA, annotation and Slurm extensions in this revision.

## Installation and first run

Python 3.8+ is required for the standard-library audits and runner. CI tests Python
3.10 and 3.12. NumPy is required for candidate sensitivity and Matplotlib for plots.
Install PLINK 1.9 separately; GEMMA is an optional external executable.

```bash
git clone https://github.com/wonlifelong/first-gwas-skill.git
cd first-gwas-skill
python -m pip install numpy matplotlib
# On Debian/Ubuntu with these packages available:
sudo apt-get install plink1.9 gemma
python gwas.py --plink plink1.9 demo --model linear --threshold 0.01 --out demo-run --json > demo.json
```

Every analysis needs a new output directory. The demo is simulated teaching data;
its 0.01 threshold is illustrative. Use a prespecified study threshold for real
data. Put `--plink PATH` before the subcommand; `--json` works before or after it.
PLINK 2 is not accepted by the runner. The default model remains logistic, so
explicitly use `--model linear` for a continuous trait.

## Defensive input and result audits

```bash
python gwas.py check --bfile cohort --json
python audit.py inputs --bfile cohort --pheno phenotype.tsv --trait height --model linear \
  --covar covariates.tsv --covar-cols PC1 PC2
python diagnose.py association.log
python audit.py logs association.log slurm.log
python audit.py results demo-run/association.assoc.linear --threshold 0.01
```

Genotype checks validate FAM rows and unique FID/IID pairs, BIM fields and unique
variant IDs, the SNP-major BED signature and expected binary size. Blank FAM rows
are ignored. Phenotype/covariate tables join on both FID and IID; missing values,
unmatched samples, nonvarying outcomes and insufficient complete cases are reported.
The covariate audit uses Gram–Schmidt orthogonalization with an intercept and scaled
columns to detect constant or numerically dependent covariates. This is a numerical
screen, not a guarantee against every per-SNP rank problem or logistic separation.

Log audits retain errors ahead of repetitive warnings. Result audits validate
headers, coordinates, P ranges and duplicate additive records; missing tests remain
distinguishable from a valid analysis with no significant hits. The runner writes
stage counts, top-20 results and diagnostic paths in its summary.

### Continuous-phenotype distribution audit

For `audit.py inputs --model linear`, `phenotype_distribution` describes the
genotype-matched samples with complete phenotype and selected covariates. It reports:

- Moment skewness, Pearson kurtosis and excess kurtosis (`kurtosis - 3`). These use
  population central moments, not bias-corrected estimators. Skewness requires at
  least three observations and kurtosis four; constant traits return null moments.
- Sample SD (`ddof=1`), mean and linearly interpolated Q1/Q3.
- FID/IID and value for observations strictly below `Q1 - 3*IQR`, above
  `Q3 + 3*IQR`, or more than `4*SD` from the mean. A zero IQR can flag any value
  outside the tied middle half; this is reported without automatic removal.

Absolute skewness above 1 and absolute excess kurtosis above 3 trigger descriptive
warnings. These thresholds are heuristics. Marginal phenotype normality is not
equivalent to residual normality, and flagged samples are not automatically deleted.

### Optional rank-based inverse normal transformation

```bash
python gwas.py --plink plink1.9 run --bfile cohort --model linear \
  --transform int --out int-run --json > int-report.json
```

The default is `--transform none`. INT is rejected for logistic models. For the
PLINK backend, it uses valid phenotypes from the final unrelated cohort, after QC
and relatedness filtering. Missing FAM values (`-9`, NA, NaN, dot) remain missing;
zero is a valid continuous phenotype. Infinite or invalid numbers are rejected.
Ties receive average ranks and the Blom rule is
`Phi^-1((rank - 3/8) / (n + 1/4))`. Empty or constant traits cannot be transformed.

`phenotype.int.tsv` preserves FID/IID and supplies PLINK through `--pheno` and
`--pheno-name INT`. It is an intermediate file retained for reproducibility.
Original inputs are unchanged. The JSON summary records method, enabled status,
formula, tie handling, valid N and the file path. Effects after INT are on the
transformed scale, not the original measurement scale. INT does not fix dependence,
confounding or model misspecification and is never enabled automatically.

## Related cohorts: optional GEMMA LMM

```bash
python gwas.py --plink plink1.9 run --bfile cohort --model linear --pcs 3 \
  --backend gemma --gemma gemma --threads 4 --transform none \
  --out lmm-run --json > lmm-report.json
python audit.py results lmm-run/association.assoc.txt --threshold 5e-8
python plot.py manhattan --input lmm-run/association.assoc.txt --threshold 5e-8 --out lmm-manhattan.pdf
python stress.py --association lmm-run/association.assoc.txt --out lmm-evidence.json
```

The backend runs PLINK missingness/MAF QC (`geno=.02`, `mind=.02`, `maf=.05`),
LD pruning and PCA, retains related individuals, computes GEMMA centered kinship
with `-gk 1`, then runs a univariate Wald LMM with `-lmm 1`. Covariates contain an
explicit intercept and PCs aligned by FID/IID to the QC FAM order. Complete-case
PC dependence and sample count are checked. The default PLINK backend retains its
existing human-style autosome/HWE filtering and related-sample removal; these are
different analysis choices, recorded here rather than silently equated.

GEMMA's phenotype comes from the QC FAM copy. With INT, ranks are computed on the
valid QC cohort, and only this working FAM copy is updated. `phenotype.tsv` records
sample IDs and values. Kinship, covariates, console logs, command arguments,
PLINK version, GEMMA help/version output, association results and top hits are saved.
The backend currently does not accept a user-provided K or additional covariates.

`audit.py`, Manhattan/QQ plots, `stress.py --association`, and `annotate.py`
recognize native GEMMA tables with `chr`, `rs`, `ps`, `p_wald`. They use the Wald
P value and map beta/SE and allele fields without changing orientation. Tables
from `-lmm 4` can be read using their Wald column; LRT-only/score-only tables are
not silently substituted. Missing P values remain missing and duplicates fail.

This is a genome-wide K, not leave-one-chromosome-out (LOCO) analysis. Proximal
contamination, computational cost of dense K, study-specific QC, and nonhuman
chromosome definitions still need consideration. Binary-trait GLMMs, polyploid
dosages and rare-variant tests are outside the implemented LMM scope. Basic PLINK
chromosome parsing still applies: an organism-specific preprocessing workflow may
be required. A kinship matrix does not by itself validate the study design.

## Leave-one-group-out candidate sensitivity

```bash
python stress.py --input maize.csv --draws 1000 --seed 2026 --out sensitivity.json
python validate.py --input maize.csv --repeats 100 --draws 100 --out calibration.csv
# Optional: attach upstream evidence for matching candidate SNP IDs
python stress.py --input candidates.csv --association lmm-run/association.assoc.txt \
  --out candidate-review.json
```

Candidate CSV columns are `sample_id`, `group`, a continuous `trait`, and one
0/1/2 dosage column per SNP. Rows must be independent lines for HC1 inference.
Missing values are blank, NA, NaN or dot; **numeric -9 is a measured trait value in
this CSV**, unlike PLINK's phenotype convention. Complete cases are marker-specific.

The model adjusts group means and compares the full slope with each deleted-group
slope and equal-size random individual deletions. Per-group random streams are
independent and reproducible from the seed. The 2.5th–97.5th percentile deletion
range is descriptive, not a confidence interval or an independently calibrated
hypothesis test. Allele-support/leverage screens can suppress inference while
retaining a descriptive slope. HC1 P values use a normal approximation, and the
interaction test uses a robust Wald statistic with Holm adjustment across estimable
candidate interactions. The simulation benchmark also compares whole-family deletion;
the CSV sensitivity analysis samples individuals.

`--association` alone validates and records upstream evidence. Combined with a
candidate CSV it requires every candidate SNP ID to exist in the association table.
It does **not** establish matching allele orientation, phenotype scale or covariates,
and it does **not** refit a GEMMA LMM for each deleted group. Summary association
tables alone cannot perform such refits. Related-cohort HC1 sensitivity remains
exploratory; do not treat its P values as kinship-corrected inference.

## Five figure types and SHA-256 provenance

```bash
python plot.py manhattan --input demo-run/association.assoc.linear --threshold 0.01 --out manhattan.svg
python plot.py qq --input demo-run/association.assoc.linear --out qq.pdf
python plot.py pca --input demo-run/structure.eigenvec --out pca.png
python plot.py genotype --input maize.csv --marker PZB00859.1 --trait-label "Ear height" --out genotype.pdf
python plot.py sensitivity --input sensitivity.json --marker PZB00859.1 --out sensitivity.pdf
```

Manhattan, QQ, PCA, genotype and sensitivity plots export PNG/PDF/SVG for publication
workflows. They provide labels, missing-data counts and relevant interpretation
notes; journal-specific dimensions, typography and scientific suitability require
review. Each plot writes a JSON sidecar containing input/output SHA-256 hashes,
script hashes, parameters, software versions and a reproducible command. Use
`--model-description` for a user-supplied description; the plotter cannot verify it.
Existing figures/sidecars are not overwritten. Association rows are parsed once
for the plot and its counts; hash passes remain to detect changing inputs.

QQ plots require all tested markers from one analysis. Completeness cannot be
verified from the table, and fewer than 100 tests trigger a display warning. Zero
P values are capped at the floating-point floor for plotting; positive values
below float range also lose precision. This does not recover exact extreme P
values. Genotype plots show raw complete-case traits; sensitivity plots distinguish
unsupported and unestimable slopes.

## Lead regions and local gene annotation

```bash
python annotate.py --input lmm-run/association.assoc.txt --annotation genes.gff3 \
  --threshold 5e-8 --window-bp 250000 --flank-bp 20000 \
  --build assembly-release --out candidates
```

Significant SNPs (`P < threshold`) are sorted within chromosome. Adjacent gaps
at most `window-bp` form connected regions; chained regions can exceed that width.
Each region's lead has the smallest P, breaking ties by position and SNP ID.
This is physical-distance grouping, **not PLINK clumping or proof of LD independence**.
Use genotype-based LD clumping/fine mapping separately when required.

GFF3 `gene` features use `ID`/`Name`; GTF features use `gene_id`/`gene_name`, with
exon/transcript intervals aggregated when needed. Coordinates are 1-based inclusive.
Chromosome labels must match exactly; no automatic renaming or liftover is performed.
The user declares the matching assembly. Results distinguish genic, strand-aware
upstream/downstream and unknown-strand relationships. Every gene within the flank
and every equally nearest gene is retained. Distance is to the gene interval;
being nearest does not imply causation. Unannotated chromosomes are explicit.

Outputs are `candidates.tsv`, `regions.json` (including member SNPs) and
`annotation.json` (parameters, assembly declaration, warnings and input SHA-256).
An analysis with no significant SNPs writes empty results with headers. The tool
does not perform enrichment, fine mapping or functional validation.

## Generate a Slurm script

```bash
python gwas.py --plink plink1.9 slurm --bfile /data/cohort \
  --workdir /tools/first-gwas-skill --run-out /results/new-run \
  --samples 1000 --snps 500000 --cpus 4 --mem-gb 16 --time 12:00:00 \
  --partition compute --backend gemma --model linear --pcs 3 \
  --out analysis.sbatch --json
bash -n analysis.sbatch
# On your cluster, after loading the required software environment:
sbatch analysis.sbatch
```

The generator does not submit jobs. Input/work/output/log paths refer to the
cluster and must be absolute POSIX paths; `--out` is the local script destination.
It writes `set -euo pipefail`, quoted arguments, input/output existence checks,
resource directives, thread limits and independent per-job logs under
`RUN_OUT.logs` (or `--log-dir`). The scheduler's bootstrap log is separate; the
runtime report goes into the job log directory. Existing outputs are protected.
The generated script uses GNU `realpath -m` (coreutils) to reject log/output
aliases through symbolic links before creating the log directory.

Sample/SNP counts are supplied by the user for planning, not read from remote data.
If memory is omitted, a conservative size-based heuristic includes dense-K storage
for GEMMA. It is not a performance guarantee. Time defaults to 24 hours; override
it and memory using site-specific benchmarks and scheduler limits. Modules,
accounts and queue policies remain cluster-specific. Linux CI checks `bash -n`;
actual scheduler execution has not been validated.

## Testing and limits

```bash
python -m unittest discover -s tests -v
```

Linux CI tests Python 3.10/3.12, real PLINK linear/logistic demos, result-audit
consistency, all five figures, INT integration, annotation and Bash syntax. It
installs GEMMA when the distro package exists and then runs real `-gk 1`/`-lmm 1`
integration. Native simulated GEMMA fixtures are mandatory regardless of package
availability; unavailable GEMMA is explicitly logged, not claimed as a real run.

Passing tests demonstrates the exercised software behavior, not statistical
calibration across all populations. Review QC, missingness, covariates, allele
coding, multiple testing, model assumptions and cohort independence. The maize
example uses public teaching data and PC1 tertiles within one cohort; these groups
are not independent replication. Cluster execution, very large cohorts and broad
real-data calibration remain outside the automated validation.

## Non-commercial terms, privacy and attribution

Original contributions are distributed under [LICENSE.md](LICENSE.md), solely for
personal/team **non-commercial learning and research**. Commercial use is prohibited,
including paid analysis services or commercial product integration. This is
source-available software, not an OSI-approved open-source license. Preserve notices,
acknowledgments and terms when redistributing permitted modifications. Third-party
software, methods and datasets retain their own licenses and reuse conditions.

The software is supplied as is, without warranty. Users must independently verify
inputs, outputs and conclusions. Fabrication, falsification, deceptive figure/data
changes and plagiarism are prohibited. Preserve original data and document
transformations/exclusions. Do not use unpublished raw research data for AI/ML
training or submit it to services that may use it for training. Local reports can
contain sensitive sample IDs and paths; review them before sharing. Follow relevant
consent, data access, institutional and publication requirements.

References: [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/),
[GEMMA manual](https://github.com/genetics-statistics/GEMMA/blob/master/doc/manual.tex),
[Marees GWAS tutorial](https://doi.org/10.1002/mpr.1608),
[rank-based INT operating characteristics](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643141/).
See [README acknowledgments](README.md#references-and-acknowledgments) for the
teaching workflow and upstream data/tool credits. Cite the exact code revision,
analysis tools and data sources used.
