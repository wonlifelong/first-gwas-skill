# first-gwas-skill

**A defensive GWAS and association analysis Agent Skill toolkit for diploid plants, autopolyploids and microbes**

![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-35698f) [![Offline tests, 149 run, 144 passed, 6 skips](https://img.shields.io/badge/Offline-149_run_%C2%B7_144_passed_%C2%B7_6_skips-11766e)](#validation) [![Non-commercial license](https://img.shields.io/badge/License-Non--commercial-65558f)](LICENSE.md)

**Catch silent errors, prevent overwrites and export publication-ready figures with SHA-256 provenance.** Use Codex, Claude Code or the CLI.

[中文](README.md) · [Guardrails](#guards) · [Install](#start) · [Diploids](#plant) · [Polyploids](#poly) · [Microbes](#microbe) · [Plots](#plots) · [Validation](#validation)

<table>
<tr>
<td width="50%" align="center"><a href="docs/figures/manhattan.png"><img src="docs/figures/manhattan.png" width="100%" alt="Manhattan · 10 chromosomes"></a><br><b>Manhattan · 10 chromosomes</b></td>
<td width="50%" align="center"><a href="docs/figures/regional.png"><img src="docs/figures/regional.png" width="100%" alt="Regional association · packed genes"></a><br><b>Regional association · packed genes</b></td>
</tr>
<tr>
<td align="center"><a href="docs/figures/heatmap.png"><img src="docs/figures/heatmap.png" width="75%" alt="LD heatmap · 24 markers"></a><br><b>LD heatmap · 24 markers</b></td>
<td align="center"><a href="docs/figures/chord.png"><img src="docs/figures/chord.png" width="66%" alt="Chord · shared features"></a><br><b>Chord · shared features</b></td>
</tr>
</table>

All four previews were rendered from synthetic data by the repository’s [plot.py](plot.py) and [plot_theme.py](plot_theme.py). Click for the 300 DPI originals.

<a id="guards"></a>
## What can go wrong silently?

| Step | Failure mode | Guardrail |
|---|---|---|
| Covariates | A temperature of −9 °C drops a sample | External covariates retain `-9`. PLINK phenotype parsing opts into the missing code. |
| Multiple testing | A P value of `1e-500` becomes zero before ranking | `multiple_testing.py` uses SQLite storage and Decimal arithmetic for ranking and adjustment. |
| Reruns | A figure gets replaced or a partial correction table appears | Figures and JSON use exclusive creation (`x` / `xb`). Completed correction tables publish atomically by hard link. |
| Autopolyploids | Five tetraploid dosages collapse into diploid calls | The dosage route rejects ordinary BED and `--hwe`, including zero. Plant preflight blocks declared unsplit polyploid BED. |
| Microbes | Sample and feature axes get swapped, or CLR is logged twice | Separate isolate and community validators check matrix orientation and model. CLR requires `--transform none`. |
| Figures | A plot loses its connection to the inputs | The adjacent `.json` records SHA-256 hashes of inputs, scripts and output, plus the command, theme version and DPI. |

PLINK 1.9 also treats numeric `-9` in covariates as missing. For linear and logistic regression, the exported copy rescales only affected columns by reversible powers of two. The report records these factors in `plink_covariate_multipliers`. Original data and phenotype missing codes are unchanged. Check association.log and NMISS for earlier runs. Use UTF-8 without BOM for FAM files. Nonfinite covariates are rejected.

QQ, Manhattan and regional plots show reported zero P values as triangles above the positive P range. Their magnitudes are unknown. QQ ranks use the original decimal P values. Exact within-group fits retain descriptive slopes only. HC1 uses asymptotic normal inference. Treat small-sample results as exploratory.

<a id="start"></a>
## Quickstart

Run each block in Bash from the repository root. Choose fresh output names for reruns. In Codex or Claude Code, ask the agent to read [SKILL.md](SKILL.md), select the preflight by sample type, explain exclusions and wait for model approval.

### 1. Install and run offline tests

Use Python 3.10+. Installation may need network access. The test suite uses local inputs. For chord plots, substitute `.[chord]` for `.[plots]` during installation.

```bash
python3 -m pip install '.[plots]'
python3 -m unittest discover -s tests -v
```

<a id="plant"></a>
### 2. Diploid plants · synthetic height GWAS

The first command uses PLINK 1.9 to create 120 samples across ten chromosomes. Inspect the reports and PCA, then type `RUN_LINEAR` at the prompt to approve the teaching analysis. The next two commands check sample alignment and phenotype quality. The last two illustrate alternative models. Only the last requires GEMMA.

```bash
PLINK=plink1.9 bash examples/plant_diploid.sh crop
python3 plant_preflight.py --bfile crop/raw --ploidy 2 --chr-count 10 --pheno crop/traits.tsv --trait height --json
python3 noise_preflight.py --pheno crop/traits.tsv --trait height --out crop/noise.json
python3 gwas.py --plink plink1.9 run --bfile crop/raw --profile agriculture --chr-set 10 --pcs 3 --pheno crop/traits.tsv --trait height --backend plink --out crop-linear
python3 gwas.py --plink plink1.9 run --bfile crop/raw --profile agriculture --chr-set 10 --pcs 3 --pheno crop/traits.tsv --trait height --backend gemma --out crop-lmm
```

For your own data, change the chromosome count, file prefix and trait. Consider kinship for tree families and related accessions. Review technical replicates and batch–provenance confounding before estimating effects. [Plant workflow](docs/PLANT_GWAS.md) · [Noise preflight](docs/NOISE_PREFLIGHT.md) · [VCF and Excel guide in Chinese](QUICKSTART.md)

<a id="poly"></a>
### 3. Autopolyploids · tetraploid dosage

Use one biallelic marker per row. Start with `CHR BP SNP REF ALT`, then unique sample IDs. Choose `hard` for integer calls or `expected` for expected ALT copies. Only `NA` denotes missing dosage. Preflight runs without R. The last command requires Rscript and **GWASpoly 2.14**.

```bash
p=tests/fixtures/polyploid
python3 polyploid.py preflight --genotypes "$p/hard.tsv" --input-format dosage-tsv --dosage-kind hard --ploidy 4 --inheritance autopolyploid --pheno "$p/pheno.tsv" --trait y --out tetra-check
python3 polyploid.py run --genotypes "$p/hard.tsv" --input-format dosage-tsv --dosage-kind hard --ploidy 4 --inheritance autopolyploid --pheno "$p/pheno.tsv" --trait y --out tetra-run
```

The adapter fits one quantitative trait with additive dosage, optional fixed covariates and leave-one-chromosome-out (LOCO) kinship. Markers with missing dosage are excluded by default. Inspect filtering in `report.json` and failed tests in `association.tsv`. Diploid analysis of subgenome-specific calls requires documented evidence. [Design contract](docs/EXTENSION_DESIGN.md)

The separate `Real GWASpoly (2.14)` CI job installs a pinned upstream commit and checks sample alignment, covariates, hard calls and expected tetraploid dosages. It rebuilds LOCO kinship matrices and verifies effects and P values with whitened regression using the same rrBLUP variance estimator. Missing R, a version mismatch or a skip fails this job. With dependencies installed, set `REQUIRE_GWASPOLY=1` and run `python -m unittest discover -s tests -p test_polyploid.py -k test_real_backend -v`.

<a id="microbe"></a>
### 4. Microbes · choose by observational unit

| Study | Matrix and model | Run dependency |
|---|---|---|
| Ecological traits of nonpathogenic isolates | Features in rows, isolates in columns. PAV accepts 0, 1 or NA. Execution supports quantitative PAV LMM with kinship. | **pyseer 1.4.2** |
| 16S, ITS or metagenomic communities | One sample per row with `sample_id` first. Declare `count` or `relative`. Default TSS + LOG. | Rscript and **MaAsLin 2 (Maaslin2 1.15.1)** |

```bash
m=tests/fixtures/microbe
python3 microbe_isolate.py preflight --features "$m/pav.tsv" --feature-format pav --phenotypes "$m/traits.tsv" --trait height --trait-type quantitative --model lmm --structure "$m/kinship.tsv" --structure-format kinship --out isolate-check
python3 microbe_abundance.py preflight --abundance "$m/asv.tsv" --input-type count --metadata "$m/metadata.tsv" --exposure temp --covariates batch --random-effects site --out community-check
```

Both preflights run offline. After reviewing sample sets, exposure, reference levels and batch, replace `preflight` with `run` in the appropriate environment and choose a new output directory. Interpret `isolate.tsv` in light of clonality and long-range LD. Preserve the Q values in `abundance.tsv` without a second BH correction. Relative associations cannot establish changes in absolute microbial load.

Community analysis detects `batch` or `sequencing_batch` by default. `--batch batch` only selects the column to check for confounding. Use `--covariates batch` for fixed adjustment or `--random-effects batch` for suitable repeated groups. Multiple unadjusted batches among retained samples trigger a warning on stderr and in the report. See `batch_checked` (column), `batch_adjusted` (model inclusion) and `encoding` (design column map).

With one retained batch there is no between-batch difference to estimate. The report sets `batch_status` to `single_level_no_adjustment_needed`. Other states are `not_checked`, `unadjusted`, `fixed` and `random`. Check `batch_level_count` and compare `fixed_effects`, `random_effects` and `encoding` against `design.tsv`. Numeric batch IDs remain continuous when used as fixed effects.

Random-effect runs retain `maaslin/fits/models.rds`, increasing memory and disk use. The adapter records per-feature `lme4::isSingular(tol=1e-4)` checks in `singularity.tsv`. Each affected feature gets a warning on stderr and in JSON. See `singular_features` for all singular fits and `singular_unassessed` for all inconclusive checks. A `singular_fit_status` of `complete` means every fit was assessed. Review variance estimates and grouping for singular fits. The original results are retained without dropping features or switching models.

Check `convergence.tsv` and JSON `fit_diagnostics` for optimizer codes, lme4 diagnostics and singularity by feature. A boundary singularity alone does not indicate nonconvergence. Nonzero codes or other lme4 convergence messages populate `nonconverged_features`. Explicit failures populate `failed_fit_features`. Missing evidence goes to `convergence_unassessed`. Estimates from nonconverged fits are retained. In `abundance.tsv`, `ok` indicates numerical results are available.

In `abundance.tsv`, the original `STATUS` describes numerical availability for one contrast. The first eight columns retain their order. Three appended columns describe the feature model across all its contrasts.

| New column | Interpretation |
|---|---|
| `FIT_STATUS` | `fitted` when estimates or diagnostics establish a fit, `fit_failed` for explicit backend failure, `unassessed` for insufficient evidence. |
| `CONVERGENCE_STATUS` | `converged`, `nonconverged` or `unassessed` for mixed models. Fixed-only runs and failed fits use `not_applicable`. |
| `SINGULAR` | `TRUE` for a singular fit, `FALSE` for a negative check, `NA` for unavailable or inapplicable checks. |

For example, `ok / fitted / converged / TRUE` indicates a numerical estimate from a converged but singular fit. Read columns by name to accommodate the wider table.

Use `heatmap --input-format effects` or `qq --input-format microbe` for abundance results. QQ plots still require the matching `report.json` beside the input. The four diagnostic columns S, N, F and U beside the heatmap indicate singularity, nonconvergence, fit failure and incomplete assessment. Codes may overlap. Red rings mark valid QQ points with model warnings. Captions count distinct features per category across contrasts. stderr and the plot's JSON sidecar list affected features.

Flagged numerical estimates remain in the plot. Missing effects appear in gray. Tests without a valid P value have no QQ point, but their diagnostics still count. Legacy eight-column tables are labeled as lacking diagnostics. Partial diagnostic columns, invalid values and inconsistent diagnoses across contrasts stop plotting.

Each filled cell marks one diagnosis on the same row. Read column positions and headings in grayscale. Up to 40 row labels are shown, prioritizing flagged features. When labels are omitted, numbers count from 1 at the top. The complete ROW, FEATURE, FLAGS table is saved by appending `.rows.tsv` to the image path, e.g. `effects.png.rows.tsv`. Legacy eight-column tables omit the strip and have no diagnostic information for blank flags. This applies to PNG, PDF and SVG.

Plots check the adjacent `report.json`. New reports (`fit_diagnostics_version=3`) store `fit_status`, `convergence` and `singular` per feature. Conflicts in the table hash, feature set, diagnostics or available summary lists stop rendering. Report `convergence=fit_failed` maps to table `FIT_STATUS=fit_failed` and `CONVERGENCE_STATUS=not_applicable`. Fixed-only fits use `singular=null` and table `NA`.

The plot sidecar records `model_diagnostics.report_check`. Direct comparisons use `matched`. Older reports without explicit fit status use `derived` based on available estimates and model information. Eight-column tables use `legacy_table` because their diagnostic fields cannot be compared. A standalone heatmap with diagnostic columns but no report emits a warning and records `no_report`. QQ plots always require the matching publication report.

For version 3 random-effect runs, keep `abundance.tsv`, `report.json`, `singularity.tsv` and `convergence.tsv` together. The order of `retained` maps backend IDs such as `f0` and `f1` to feature names. Heatmaps and QQ plots check backend SHA-256 digests, feature coverage, singularity, convergence, optimizer codes and diagnostic messages. Missing files, duplicate IDs or conflicts stop rendering. These checks do not refit models or authenticate all four files against coordinated changes.

The plot JSON records `model_diagnostics.backend_check` as `matched` for full comparisons, `partial` for limited comparisons, `unavailable` for insufficient evidence or `not_applicable` for fixed-only runs. Missing backend files in older random-effect runs trigger warnings.

The separate GitHub Actions job `Real MaAsLin 2 (1.15.1)` installs the pinned backend commit and checks three batch configurations, mixed-model diagnostics and provenance for both plots. Missing R, a version mismatch or a skipped test fails this job. With dependencies installed, set `REQUIRE_MAASLIN2=1` and run `python -m unittest discover -s tests -p test_microbe_abundance.py -k test_real_maaslin -v`.

The standalone `Real pyseer (1.4.2)` CI job installs the backend from a pinned upstream commit in an isolated Python 3.10 environment. It checks sample alignment on shuffled synthetic inputs and compares effects and P values for kinship and identity matrices. Missing pyseer, a version mismatch or a skipped test fails the job. With pyseer 1.4.2 on PATH, set `REQUIRE_PYSEER=1` and run `python -m unittest discover -s tests -p test_microbe_isolate.py -k test_real_pyseer -v`.

<a id="plots"></a>
### 5. Export PNG, PDF or SVG

The first two examples use bundled tables. The last two use the teaching run from section 2. The example threshold is 0.05 divided by 1,000 simulated markers. Define the testing family for your study before choosing a cutoff.

```bash
python3 plot.py heatmap --input tests/fixtures/microbe/asv.tsv --labels both --dpi 300 --out asv.png
python3 plot.py genotype --input maize.csv --marker PZB00859.1 --trait-label "Ear height" --dpi 300 --out maize.png
python3 plot.py manhattan --input crop/height.assoc.linear --threshold 5e-5 --dpi 300 --out height.png
python3 plot.py qq --input crop/height.assoc.linear --dpi 300 --out height-qq.png
```

Use `heatmap --input-format effects` for community coefficients. For microbial QQ, use `qq --input-format microbe` with the complete result beside its original `report.json`. LD heatmaps sort by chromosome and position when coordinates are present. Gray cells mark unreported pairs, preserving measured zeros.

<a id="validation"></a>
## Validation scope

- **Minimal Linux environment** · Python 3.12 without R, PLINK, pyseer or pyCirclize. Of 149 tests run, 144 passed and five skipped. One additional PLINK class skipped during setup, giving six skip events and zero failures.
- **GitHub Actions** · Python 3.10 and 3.12 passed regression tests, PLINK demos, plotting, the GEMMA extension workflow and the plant tutorial. The separate public maize benchmark requires network access. [Main branch run](https://github.com/wonlifelong/first-gwas-skill/actions/runs/51335125316)
- **Validation scope** · CI runs GWASpoly, pyseer and MaAsLin 2 on synthetic fixtures. Assess population structure, model suitability and calibration separately for each study.

Cross-platform CI runs the regression suite on Windows Server 2025 and Intel macOS 15 with Python 3.12, PLINK 1.9 (2024-10-22), base R and plotting dependencies. Real PLINK demos cover paths containing spaces and PNG output. Windows skips two POSIX Bash/symlink runtime tests that run on Linux and macOS; Slurm path checks use the configured Python interpreter to resolve symlinks and missing path components on Linux and macOS. Real GEMMA and the three pinned backend integrations run on Linux. Slurm coverage is limited to script generation and preflight path checks, without scheduler submission. The separate Apple Silicon job runs the full regression suite on macOS 15 with native ARM64 Python 3.12, R 4.4.3 and the ARM64 slice of the official universal PLINK 1.9.0-b.7.7 (2024-10-22) binary. It also uses Rosetta to run the x86_64 slice of the same binary from native ARM64 Python and retests paths containing spaces, real linear/logistic association, result auditing and Manhattan/QQ output. CI verifies the runner, interpreter, R and PLINK architectures. Missing Rosetta or a skipped required integration fails the job. Real GEMMA and the three pinned backend integrations remain Linux-only. Rosetta coverage applies to the Intel PLINK subprocess, with Python and R running natively.

## Research use and attribution

Original contributions are [source-available for non-commercial learning and research](LICENSE.md) by individuals and teams. Commercial services and product integration are prohibited. Respect third-party terms and preserve notices. The software is provided as is. Preserve raw data, document exclusions and verify results independently. Fabrication, falsification, deceptive figure edits and plagiarism are prohibited. Do not train models on unpublished raw research data or upload it to services that may reuse it for training. Check logs, figures and JSON for identifiers and paths before sharing.

[Workflow](WORKFLOW.md) · [Archived advanced guide to INT, GEMMA, sensitivity checks, annotation and Slurm](https://github.com/wonlifelong/first-gwas-skill/blob/bc39369ea150da501afa833794842059425f5891/README_EN.md#defensive-input-and-result-audits)

The teaching sequence draws on [Marees et al.](https://doi.org/10.1002/mpr.1608) and their [tutorial](https://github.com/MareesAT/GWA_tutorial). Analysis tools include [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/). The skill structure draws on firstsun-dev’s [Book Distiller](https://github.com/firstsun-dev/skills/tree/main/custom/basic/book-distiller). The bundled `maize.csv` derives from [GAPIT teaching data](https://github.com/jiabowang/GAPIT/tree/ddf839ada45b668d821a8e324d477f7fc54a6e71/Documents). Cite the code revision, software and data used.
