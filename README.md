# miRSpec

<!-- badges: start -->
[![R-CMD-check](https://github.com/DaikiKumakura/miRSpec/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/DaikiKumakura/miRSpec/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24988929.svg)](https://doi.org/10.5281/zenodo.24988929)
[![r-universe](https://daikikumakura.r-universe.dev/badges/miRSpec)](https://daikikumakura.r-universe.dev/miRSpec)
<!-- badges: end -->

**Which comparator group does your diagnostic test fail on?**

A blood test for one cancer meets benign conditions of the same organ, other
cancers and healthy people. Its specificity is usually reported once, on
pooled controls, which can hide a group that is falsely called positive far
more often. miRSpec audits a diagnostic score against **every comparator group
separately**, chooses thresholds that keep the false-positive rate below a
limit **in all groups at once**, and tells you when your groups are too small
to make that claim.

It works with scores from any model (logistic regression, random forest, a
published panel), and also provides simple panel selection for circulating
microRNA or other omics data.

## Installation

```r
# development version
install.packages("miRSpec", repos = c("https://daikikumakura.r-universe.dev",
                                      "https://cloud.r-project.org"))
# or
# remotes::install_github("DaikiKumakura/miRSpec")
```

The package depends only on base R (`stats`, `graphics`).

## In three calls

```r
library(miRSpec)

# 1. Per-group AUROC (DeLong CI) for held-out scores from any model
audit_specificity(scores, group, target = "cancer")

# 2. Threshold bounding FPR <= 5% in every comparator group (95% confidence),
#    from an independent calibration set
thr <- calibrate_threshold(cal_scores, cal_group, target = "cancer", max_fpr = 0.05)

# 3. Per-group sensitivity / FPR with Wilson CIs at that threshold
audit_specificity(scores, group, target = "cancer", threshold = thr)
```

Actual output on simulated data (`vignette("miRSpec")`), where the benign group
shares part of the cancer signal and a pooled panel was fitted:

```
Specificity audit: target 'cancer' vs 3 comparator group(s)
  Positive when score > 14.2066; per-group FPR limit 0.05
 group        n  AUROC                rate                             flag
 cancer       80                      sensitivity 0.000 [0.000, 0.046]
 benign       80 0.613 [0.521, 0.697] fpr 0.025 [0.007, 0.087]         fpr_upper_above_max
 other_cancer 80 1.000 [0.996, 1.000] fpr 0.000 [0.000, 0.046]
 healthy      80 1.000 [1.000, 1.000] fpr 0.000 [0.000, 0.046]
  Worst comparator: benign
```

Against healthy people and other cancers the panel looks perfect; the benign
group forces the threshold so high that sensitivity collapses.

Before collecting samples, `plan_sample_size()` gives the comparator sizes a
threshold guarantee needs (at FPR 5% / 95% confidence: 59 per group for one
group, 72 for two, 86 for four, 104 for ten). If a group is too small,
`calibrate_threshold()` returns `NA` and names it, and the audit falls back
to rank-based metrics with a warning.

## Functions

| Function | Purpose |
| --- | --- |
| `audit_specificity()` | Per-group AUROC and, at a threshold, FPR/sensitivity with intervals and flags; `print`, `plot`, `as.data.frame` methods. |
| `calibrate_threshold()` | Threshold bounding the FPR in all comparator groups simultaneously (order-statistic rule of Tong, Feng & Li 2018, Bonferroni over groups); reports groups that are too small. |
| `plan_sample_size()` | Calibration and verification sample sizes per comparator group. |
| `fit_panel()`, `score_panel()` | Small marker panels with pooled or comparator-aware (`"worst_group"`) ranking. |
| `compare_panels()` | Compare selection rules on identical, optionally blocked (patient, array) cross-validation folds by worst-group AUROC. |
| `estimate_effects()`, `estimate_specificity()` | Single-feature Hedges' *g* and specificity tests (intersection-union of minimum-effect and equivalence tests). |
| `simulate_cohort()` | Multi-group cohorts with known shared and specific signal. |

See `vignette("miRSpec")` for a worked example.

## What the public-data analyses show

The `analysis/` folder (not part of the package) reproduces the evaluations:

- **Pipeline check** (GSE106817, ovarian cancer vs non-cancer): held-out AUROC
  0.980 for a 10-feature panel and 0.999 for L1 logistic regression.
- **Benchmark** (GSE112264, prostate cancer vs negative biopsy and ten other
  cancers; protocol fixed before the data were opened): every method separated
  **bladder cancer** worst (AUROC 0.82–0.90 vs ≥0.99 for most other
  comparators), something a pooled specificity would hide. Comparator-aware
  selection did **not** improve sensitivity over pooled selection, and the
  pre-specified primary comparison was not estimable because 50-sample
  comparator groups are too small to calibrate an 11-group FPR guarantee.
  [Full results](analysis/RESULTS_GSE112264.md).
- **Published panels** (ten lines each): the 2-miRNA prostate panel (Urabe
  2019) separates negative biopsies (AUROC 0.98) but not several other
  cancers (0.49–0.55); the 10-miRNA ovarian panel (Yokoi 2018) separates
  non-cancer (0.995) but not esophageal cancer (0.49) or borderline tumors
  (0.62); the 7-miRNA bladder panel (Usuba 2019) is close to specific
  (weakest: biliary tract 0.83). Marker sets refitted, one split.
  [Details](analysis/RESULTS_published_panels.md).

## Assumptions and limits

Calibration samples must be independent of model fitting and resemble future
samples of each group (population, site, storage, assay). The threshold
guarantee is simultaneous over groups and holds over repeated calibration
draws; per-group intervals are not adjusted for multiplicity. Group
differences confounded with site or batch are not disease differences.

## Citation

`citation("miRSpec")`. Development of this package was carried out with an AI
coding assistant (Claude, Anthropic); the maintainer reviews releases.

## License

MIT
