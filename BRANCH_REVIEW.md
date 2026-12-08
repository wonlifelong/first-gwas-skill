# Upgrade branch reconciliation (2026-12-08)

Compared main `616f3cbdd671aee8763c0cef3eaf09eb6b710840` with
`codex/gwas-workflow-upgrade` at `1e686b60dddffa88dba496b9efeca1c9f61b9632`.
There are eight main-only and six upgrade-only commits. All six are patch-unique
according to `git cherry`; that does not mean all their behavior is absent from main.

| Upgrade commit | Value still absent from main | Minimal disposition |
| --- | --- | --- |
| `2fbe789` | Nonhuman chromosome/QC/LD options; phenotype validation inside the driver; Bonferroni/BH exports; balanced whole-family deletion reference; extra plots, annotation/enrichment, record collection and example assets | Defer feature modules. Main already has five plot commands and stronger input/output validation. This 44-file commit also changes licensing and defaults, so do not cherry-pick it wholesale. |
| `6fd401c` | README preview images | Optional documentation-only follow-up; keep current usage and licensing text. Figures need regeneration against the retained CLI before claiming current validation. |
| `d10f917` | Detailed documentation for upgrade-only commands | Defer until those commands exist; current main already documents its own CLI. |
| `5474beb` | Decimal preservation of extreme P values; BH/Bonferroni arithmetic; non-finite fit and singular covariance guards; family-dependence suppression | Transplant only finite-fit and covariance guards now. Main already has stronger allele-support/leverage screens; preserve them. Decimal parsing requires a coordinated parser, ranking, JSON and plotting change and separate tests. Family handling depends on the earlier family feature. |
| `516587b` | Python 3.10/3.12 CI coverage; dependency-free core checks | Transplant the Python matrix into existing `tests.yml`. Do not relocate files into `scripts/`, `tests/`, and `examples/`, or add a duplicate workflow. Separate stdlib-only test isolation is optional follow-up. |
| `1e686b6` | Explicit threshold provenance and omitted-log counts | Defer these reporting additions. Covariate rank checks, malformed BIM rejection and prioritization of errors are already implemented on main, with regression tests. |

## Minimal cherry-pick plan

No whole commit is safe to cherry-pick without pulling unrelated changes or older
versions of main's safeguards. The minimum useful integration is a selective
backport of two commits, in dependency order:

1. `5474beb`: only non-finite HC1 fit and unstable Wald covariance guards from
   the original root-level `stress.py`, plus adapted tests. Preserve main's
   allele-support screens, complete-group coverage and normal inference.
2. `516587b`: only the Python 3.10/3.12 test matrix, applied to the existing
   workflow. Preserve its real PLINK linear/logistic demos and plotting checks.

These selected changes are implemented with the requested CLI fixes. No directory
migration, licensing change, figure replacement or broad plotting rewrite is included.
This is a selective backport, not a claim that the six original commits were merged.

For a future feature pass, the smallest coherent sequence is: (a) Decimal P parsing
plus all consumers and extreme-value tests from `5474beb`; (b) opt-in nonhuman/QC
and phenotype preflight from `2fbe789`; (c) balanced family deletion from `2fbe789`
together with family inference suppression from `5474beb`. Review each independently.
Do not use `git cherry-pick 2fbe789^..1e686b6` on current main.

## Inference decision

Retain HC1 asymptotic normal P values and the matching approximate 1.96-SE intervals.
Residual df is `n - number_of_groups - 1`; it scales HC1 but does not provide an exact
Student-t law for heteroskedastic sandwich standard errors. Using t with this df is
an optional approximation, not an automatic statistical correction. Changing only
P values would also make them inconsistent with the current intervals. A future
opt-in t approximation should change both P values and intervals and be calibrated
under the intended design. It does not correct family/kinship dependence.

Reference: https://www.statsmodels.org/v0.15.0/generated/statsmodels.regression.linear_model.OLSResults.get_robustcov_results.html

## Branch cleanup

Preserve the complete old branch as tag `archive/gwas-workflow-upgrade-2026-12-08`
at `1e686b60dddffa88dba496b9efeca1c9f61b9632` before retiring its active branch.
Unselected features remain recoverable from that tag. Keep the new repair branch
based directly on main, with no merge of the obsolete layout. Remote retirement
must be conditional on the old branch still pointing to the audited SHA.
