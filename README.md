## Microbial ecological associations

These two routes use UTF-8 TSV inputs and separate output directories. Both
accept `preflight` without external executables. Replace it with `run` and
choose a **new** directory for fitting. Neither route uses BED, PLINK, HWE
or diploid heterozygosity filters. The examples use synthetic data.

### Nonpathogenic isolates

```sh
python microbe_isolate.py preflight \
  --features tests/fixtures/microbe/pav.tsv --feature-format pav \
  --phenotypes tests/fixtures/microbe/traits.tsv --trait height \
  --trait-type quantitative --model lmm \
  --structure tests/fixtures/microbe/kinship.tsv --structure-format kinship \
  --out isolate-check
```

The first column is `feature_id`, followed by unique isolate IDs. Use 0, 1
or NA. Missing features are excluded before fitting. For confirmed haploid
SNPs, a dot also means missing. Sample tables begin with `sample_id` or
`isolate_id`. All sample sets must match, including both structure axes.
Optional `--covariates FILE` supplies numeric columns. Set `--min-carriers`
to require that many carriers and noncarriers (default 1).

Use pyseer 1.4.2 in a dedicated environment for quantitative PAV LMM with
kinship. Unitig, SNP, fixed effects and binary traits are preflight only.
Binary LMM is rejected. Use distance matrices with fixed-effect preflight.
`isolate.tsv` reports FEATURE_ID, P, BETA, N and STATUS. Review feature QC,
pattern counts and pyseer notes before interpreting correlated signals.

### Community abundance and environmental exposure

```sh
python microbe_abundance.py preflight \
  --abundance tests/fixtures/microbe/asv.tsv --input-type count \
  --metadata tests/fixtures/microbe/metadata.tsv --exposure temp \
  --covariates batch --random-effects site --normalization tss --transform log \
  --out community-check
```

Both tables have a unique `sample_id` first and one row per sample.
Declare nonnegative integer `count` or `relative` fractions summing to one.
Selected metadata fields use NA for missing values. Review exclusions and
the prevalence threshold (`--min-prevalence 0.1`). The default batch check
recognizes batch or sequencing_batch. Use `--batch NAME` for another field.
Include batch explicitly in covariates to adjust for it. Numeric exposures
use a per-unit contrast. Categorical exposures use the first sorted level
as baseline unless `--reference LEVEL` is given. Supplying a reference
also treats numeric codes as categories.

Use Rscript with Maaslin2 1.15.1. The default is TSS with LOG. For CLR use
`--normalization clr --transform none` (package adds 1 before CLR).
`abundance.tsv` reports FEATURE, EXPOSURE, CONTRAST, BETA, P, Q, N and STATUS.
Keep the backend Q across fitted terms. Never apply BH again. Relative
associations cannot establish changes in absolute microbial load.

### Plots

For runs saved to `isolate-run` and `community-run`, keep each complete
result beside its original report. QQ validates its hash and test counts.

```sh
python plot.py qq --input-format microbe --input isolate-run/isolate.tsv --out isolate-qq.svg
python plot.py qq --input-format microbe --input community-run/abundance.tsv --out community-qq.svg
python plot.py heatmap --input tests/fixtures/microbe/asv.tsv --labels both --out asv.svg
python plot.py heatmap --input-format effects --input community-run/abundance.tsv --out effects.svg
```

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

# First GWAS Skill

[中文使用指南](QUICKSTART.md) · [English](README_EN.md) · [Repository overview](README.md)

A Chinese-language skill and command-line toolkit for learning, running, and troubleshooting a first genome-wide association study (GWAS). It checks inputs and existing results, runs a baseline PLINK 1.9 workflow, and shows how candidate SNP estimates change when a group is left out.

## Disclaimer and permitted use

This repository is provided free of charge, with its source code publicly
available, solely for personal and team non-commercial learning and research
analysis. Commercial use is prohibited. The author's original contributions
are covered by the [non-commercial source-available terms](LICENSE.md).
Third-party software, methods, and datasets remain subject to their own rights
and terms.

The author developed this project by referring to and building on previous
research, tutorials, and software, credited below. Implementation errors,
statistical limitations, and inaccurate outputs may occur. Independently
double-check the inputs, methods, code outputs, and conclusions before relying
on results or including them in a publication. Users remain responsible for
their analyses and reporting.

Data fabrication, falsification, deceptive alteration of data or figures,
plagiarism, and other forms of academic misconduct are prohibited. Preserve
original data and document legitimate cleaning, exclusions, transformations,
and analysis decisions. Clearly identify simulations and exploratory findings.

Do not use unpublished raw research data to train or fine-tune AI or machine
learning models. Do not upload such data to services that may retain or reuse
it for model training. Use public or synthetic examples for shared debugging,
and check your institution's data handling rules before using external services.

The software is provided "as is," without warranty. The author cannot guarantee
the accuracy, completeness, fitness for a particular purpose, or publication
suitability of any output. The full use terms and limits of liability appear
in [LICENSE.md](LICENSE.md).

- [Quick start with your VCF and Excel phenotype table (Chinese)](QUICKSTART.md)
- [Workflow reference (Chinese)](WORKFLOW.md)
- [Agent instructions (Chinese)](SKILL.md)

## Install and run

Clone the complete repository so the scripts and guides are available together. For agent use, restart the session after installing, or ask the agent to read `SKILL.md` in the checkout.

```bash
dest="$HOME/.agents/skills/marees-gwas"
mkdir -p "$(dirname "$dest")"
git clone https://github.com/wonlifelong/first-gwas-skill.git "$dest"
python3 "$dest/gwas.py" --help
python3 "$dest/audit.py" --help
```

The input, log, and result audits require Python 3.10+ and can inspect an existing run without PLINK. The association workflow requires [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/). If your cluster uses environment modules, load its PLINK module first.

```bash
python3 "$dest/diagnose.py" /path/to/association.log
python3 "$dest/audit.py" logs /path/to/association.log /path/to/slurm.out
python3 "$dest/gwas.py" demo --model linear --threshold 0.01 --out first-demo --json > report.json
```

Use `--plink /path/to/plink` before the subcommand if the executable is outside your PATH. Each run needs a new output directory. The JSON report records status and output paths; `counts.tsv` records sample and variant counts by stage.

After the species and study-design review in [WORKFLOW.md](WORKFLOW.md), an eligible real cohort can use `run --bfile PREFIX --model linear` for a quantitative phenotype, or `--model logistic` for a case–control phenotype. The automated runner takes its phenotype from the sixth FAM column. The quick start documents the route with a separate phenotype table. Use unique variant IDs before running LD pruning. Input audits report unmatched samples, unusable phenotypes, and, when supplied, rank or sample-count problems in the complete-case covariate matrix.

The legacy PLINK profile uses PCA-adjusted regression and human-style autosome and HWE filters. For plant panels, review the chromosome definitions and filtering rules before using the manual workflow. For related continuous-trait cohorts, the optional `run --backend gemma --model linear` backend computes a kinship matrix and runs a GEMMA LMM; see [English usage and limits](README_EN.md). The workflow counts additive test rows below the selected threshold; linked markers can contribute several rows for the same region. Windows smoke tests and GitHub Actions Linux demos have run for both models. The `slurm` command generates scripts tested with `bash -n`; submission to an actual scheduler remains untested.

For plant studies, first establish ploidy, assembly and chromosome labels, mating system, population structure, kinship, environmental effects, and the phenotype observation unit. Agents should inspect available metadata and ask for missing facts before starting conversion, QC or the default automated runner. Record biological metadata as declarations with their sources. Read-only checks can proceed while model-critical information is unresolved.

```bash
python3 plant_preflight.py --bfile cohort --json
```

Supply confirmed metadata through the options listed by `plant_preflight.py --help`. Exit 0 means the input checks passed; inspect `method_warnings` and `unverified` before choosing a model. Selfing and inbred panels need study-specific HWE and LD decisions. Related quantitative-trait panels may require GEMMA or an appropriate GAPIT model. Clonal replicates and multi-environment observations require an explicit sampling unit and treatment of environmental and repeated effects. The [workflow decision table](WORKFLOW.md) gives the conditions and actions.

Use the [diploid plant guide](docs/PLANT_GWAS.md) and `bash examples/plant_diploid.sh NEW_OUTPUT_DIRECTORY` for the synthetic teaching workflow. It carries chromosome parameters through each PLINK step and pauses for model review before association. The guide records the current execution-validation limits. The bundled maize candidate table remains useful for the sensitivity examples below.

Report four separate conclusions: valid input structure, successful execution, model suitability for the design, and biological interpretation supported by evidence. Logs and exit codes establish execution; model diagnostics and design evidence establish suitability; LD, matched annotation and independent replication inform biological interpretation. Select the multiple-testing family and threshold explicitly for plant analyses.

## Plot your results

Install NumPy and Matplotlib with `python -m pip install numpy matplotlib`.
The plotting commands run locally and accept PNG, PDF, or SVG output filenames.
Choose a fresh output filename for each plot. Parent directories are created automatically.

Each plot also writes `<output>.json` with input and output SHA-256 hashes,
plot parameters, Python/NumPy/Matplotlib versions, the plotting script hash, and
a command argument list using file basenames. Add `--model-description` to record
the upstream model. This text is user supplied; the plotter cannot reconstruct
or verify the original model from an association table. Both filenames must be
unused. Keep the record alongside the figure and original inputs. Review filenames
and free-text labels before sharing the record.

| Command | Input | Display |
| --- | --- | --- |
| `manhattan` | PLINK 1.9 additive association results | Genomic position against -log10(P), with an explicit threshold |
| `qq` | The same association results | Observed against expected -log10(P) |
| `pca` | PLINK eigenvectors, with or without a header | Two principal components, optionally colored by group |
| `genotype` | Candidate SNP CSV | Raw trait boxplots and points for dosages 0, 1, and 2, with complete-case counts |
| `sensitivity` | JSON from `stress.py` | Full and deleted-group slopes plus random-deletion ranges |

```bash
python plot.py manhattan --input first-demo/association.assoc.linear --threshold 0.01 --out figures/manhattan.png
python plot.py qq --input first-demo/association.assoc.linear --out figures/qq.png
python plot.py pca --input first-demo/structure.eigenvec --out figures/pca.png
python plot.py genotype --input maize.csv --marker PZB00859.1 --trait-label "Ear height" --out figures/genotype.png
python stress.py --input maize.csv --draws 1000 --out maize-plot-results.json
python plot.py sensitivity --input maize-plot-results.json --marker PZB00859.1 --trait-label "Ear height" --out figures/sensitivity.png
```

The demo threshold above matches the example use of 0.01; set `--threshold` to the
threshold used in your actual analysis. Both association plots use valid `ADD`
rows and report missing P counts. Zero P values are plotted at the smallest
positive floating-point value and counted in the caption. This display cap
does not recover the original P value.

Duplicate additive records with the same chromosome, position, SNP ID, and test
are rejected, including duplicates with missing P values. Run each trait/model
separately. QQ plots should use all tested markers from that analysis. The plot
and provenance record state that completeness is unverified; the command also
warns when fewer than 100 valid tests provide little tail resolution. This
100-test cutoff is a display heuristic. A QQ plot cannot establish that a
candidate association is true.

PCA supports `--x-pc 1 --y-pc 2` and an optional `--groups groups.tsv` table
with `FID IID group` columns. Matching uses both IDs and requires a group for
every plotted sample. Axes identify PC numbers; explained-variance percentages
require additional eigenvalue information.

Candidate CSV columns follow the sensitivity format below. For a single group,
use one consistent group label with the genotype command. Trait plots show raw
distributions; adjusted effect estimates come from the analysis model. Sensitivity
plots show crosses for descriptive slopes with inference suppressed and explicitly
label unestimable groups. The horizontal ranges summarize random deletions.
They do not provide confidence intervals or a calibrated false-positive test.
Use `--title` and `--trait-label` to supply the study's labels and units.

## Candidate SNP sensitivity analysis

Install NumPy to run the sensitivity analysis and the simulation benchmark. Run these commands from the repository root with fresh output filenames.

```bash
python -m pip install numpy
python stress.py --input maize.csv --draws 1000 --seed 2026 --out maize-results.json
python validate.py --input maize.csv --repeats 100 --draws 100 --out calibration-new.csv
```

The input CSV contains `sample_id`, `group`, a quantitative `trait`, and one 0/1/2 dosage column per candidate marker. Each row represents one independently sampled line. Complete cases are selected separately for each marker. The report counts all markers, markers with estimable slopes, and markers with inferential results. It retains per-marker diagnostics and exits with an error if no slope can be estimated.

The model fits group fixed effects and an additive dosage slope. For each full, group-specific, or deleted-sample fit, the report includes genotype counts and within-group dosage support. HC1 standard errors, approximate confidence intervals, and P values are reported only when at least five lines carry each allele in groups with variable dosage and no single line accounts for more than 20% of the within-group dosage sum of squares. These are heuristic screens. A slope may still be reported descriptively when inference is suppressed. The Wald interaction test requires inferential estimates in all groups. HC1 and Wald calculations assume independent lines; for family or kinship correlation, use a model appropriate to that design.

### Real-data example with maize ear height

False positives remain possible after these screens. Group fixed effects and HC1
standard errors do not model kinship, within-family dependence, or omitted
covariates. Use a model suited to the sampling design for formal association
inference. In sensitivity reports, effect `p` values are unadjusted; interaction
`p_holm` values adjust the estimable interaction tests across markers in the
current input. Selecting candidates with the same data adds selection effects
that this adjustment does not address. Record how candidates were chosen and
compare the original association model with the sensitivity model.

![Maize ear-height estimates after omitting each PC1 tertile](docs/figures/maize-sensitivity.png)

The figure was generated from a fresh run of the checked-in `maize.csv`. It uses [GAPIT's public teaching data](https://github.com/jiabowang/GAPIT#example) and the first three chromosome 1 markers meeting the example's call-rate and variability filters. PC1 was computed from markers on other chromosomes and divided into tertiles. The three panels show 273, 268, and 274 complete lines, respectively. To rebuild the input, run `python maize_example.py mdp_traits.txt mdp_genotype_test.hmp.txt maize-rebuilt.csv`.

Each dot is the slope after leaving out one tertile. Each bar spans the empirical 2.5th to 97.5th percentiles of supported fits after randomly removing the same number of lines. The report also gives the fraction of draws that supported inference. The bars describe sensitivity to random deletion. They provide neither confidence intervals nor independent replication. The markers were selected for demonstration, and the PC1 tertiles are groups within the same cohort.

### Simulation benchmark for family structure

![Deletion benchmark comparing random individuals and whole families](docs/figures/deletion-calibration.png)

This figure was generated by rerunning `validate.py`. Under equal simulated slopes, the leave-group-out estimate fell outside the reference range in 12 of 100 repeats with random individual deletion and 2 of 100 with random whole-family deletion. With a simulated slope difference in one group, those counts were 80 and 48. These frequencies describe the simulated scenarios. Whole-family deletion is implemented in the benchmark; the CSV sensitivity tool currently samples individual lines.

Rebuild both figures from the outputs above with Python and base R.

```bash
python examples/maize_plot_data.py maize-results.json > maize-effects.csv
Rscript examples/plot_examples.R maize-effects.csv calibration-new.csv docs/figures
```

## Current scope and known limitations

- The default PLINK runner uses PCA-adjusted ordinary regression and fixed
  human-style filtering defaults. Plant chromosome definitions, HWE assumptions,
  extra covariates, and related panels need study-specific analysis choices.
- Candidate sensitivity fits adjust group means and assume independent lines.
  The separate GEMMA backend models kinship in the association scan. Candidate
  HC1 sensitivity still does not refit that LMM or model family dependence.
- The 0/1/2 candidate CSV describes diploid allele counts and continuous traits.
  Encode missing values as empty, NA, NaN, or a dot. A numeric -9 in this CSV is
  treated as a measured trait value; the PLINK phenotype-table audit uses -9 as
  its missing-value convention.
- Preflight checks identify some unusable inputs. Per-marker genotype missingness,
  collinearity with a SNP, and logistic separation can still cause an association
  test to fail. Check the association logs and missing-test counts.
- QQ plots cannot detect whether an input was preselected. Sensitivity ranges
  and passing automated tests do not establish the truth of an association.
- Public teaching data retain upstream reuse terms. Local report files can contain
  sensitive identifiers and paths, and external AI or file sharing has its own
  data handling settings.
- Linux CI covers simulated PLINK workflows and example plotting. Slurm execution,
  very large cohorts, and comprehensive calibration across real sampling designs
  remain unverified.

## Data privacy and responsible research use

The command-line scripts read and write files on the machine that runs them. Git pushes, GitHub issue attachments, cloud notebooks, and uploads to AI services are separate sharing actions. Keep non-public genotypes, phenotypes, sample IDs, and linkage keys in an approved workspace. Before sharing logs or JSON, review them for sample or variant identifiers, small group counts, association results, command lines, and local paths. Share only the information needed to reproduce the problem, preferably with a synthetic example.

The bundled `maize.csv` is derived from named maize lines in the public GAPIT teaching data. The other bundled example tables are simulated. Public access to an upstream dataset does not settle its reuse or redistribution terms. Check those terms and cite the data source when reusing the example. For your own study, follow the applicable consent, access, and ethics requirements.

Report sample and variant exclusions, covariates, the model, and the multiple-testing procedure. Cite this repository at the version or commit used and cite the analysis tools and datasets as appropriate. Keep original outputs and a record of analysis choices. Present simulations as simulations, report exploratory analyses as such, and use an independent cohort for claims of independent replication. Authors are responsible for verifying reported results and following their institution's and journal's disclosure requirements, including any requirements for AI assistance.

## References and acknowledgments

- Marees et al. provided the teaching sequence for quality control, population structure, and association testing. [Tutorial repository](https://github.com/MareesAT/GWA_tutorial) · [Paper](https://doi.org/10.1002/mpr.1608)
- PLINK 1.9 performs genotype conversion, filtering, PCA, and association regression. [PLINK documentation](https://www.cog-genomics.org/plink/1.9/)
- firstsun-dev's Book Distiller informed the approach to turning tutorial material into a reusable skill. [Book Distiller](https://github.com/firstsun-dev/skills/tree/main/custom/basic/book-distiller)

## Optional phenotype, LMM, annotation and cluster tools

See [README_EN.md](README_EN.md) for continuous-phenotype skewness/kurtosis and
outlier auditing, opt-in Blom INT, native GEMMA Wald result compatibility,
physical-distance lead regions and GFF3/GTF gene annotation, and Slurm generation.
The default PLINK commands and non-commercial terms remain unchanged.

### Reproducible public plant regression benchmark

Run `python tests/benchmark_public_maize.py` to download the two public GAPIT maize
teaching inputs from commit `ddf839ada45b668d821a8e324d477f7fc54a6e71`, verify their
SHA-256 checksums, and rebuild all 279 sample rows, PC1 tertile labels, ear heights,
and three candidate genotypes. An independent full dummy-variable OLS/HC1
calculation checks the sensitivity model's effect and standard error (relative
tolerance 1e-9, absolute tolerance 1e-10), with complete counts 273, 268 and 274.
For offline runs, supply `--source-dir PATH` containing both original files.
Linux CI runs this benchmark on Python 3.10 and 3.12. This validates data handling
and candidate-model calculations; the PC1 tertiles are not independent biological
validation, and this benchmark does not compare GEMMA against a published GWAS.

Multiple-testing corrections use a temporary SQLite database in the output
folder, so full result rows and duplicate identities do not accumulate in Python
memory. Allow disk space for the database, sorting and staged output. Publication
uses a same-filesystem hard link after successful writing and flushing; filesystems
without hard-link support fail without publishing a partial output. Existing
outputs are never overwritten. Regional LD input must contain a pair involving
the requested lead SNP; missing R2 values remain unavailable.

表型与分型噪声预检及合成实验见 [使用说明](docs/NOISE_PREFLIGHT.md)。
