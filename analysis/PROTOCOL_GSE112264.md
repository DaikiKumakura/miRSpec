# Pre-specified benchmark protocol: GSE112264

Written and committed **before** downloading or inspecting the GSE112264
expression values. Any later deviation is reported as a deviation, with its
reason, next to the results.

## Question

On a large public serum miRNA cohort with several comparator groups, does
comparator-aware ("worst_group") panel selection give higher sensitivity than
pooled selection at a threshold that bounds the false-positive rate in every
comparator group? The same question is asked for a group-reweighted L1
logistic regression versus a plain L1 logistic regression. A negative or null
answer is a valid result and will be reported.

## Data and groups

- Source: GEO Series Matrix of GSE112264 (3D-Gene, GPL21263), values used as
  deposited (no re-normalization across splits).
- Target: prostate cancer.
- Comparators: negative prostate biopsy, and every other diagnosis group in the
  series that is a disease group collected at the same institution.
- Healthy/non-cancer volunteers reported as collected at other hospitals are
  **excluded from the primary analysis** (site and storage confounding) and
  used only in a labeled sensitivity analysis.
- Groups are taken from the GEO sample annotation. Samples whose diagnosis
  cannot be mapped are excluded and counted.

## Pre-checks (run before any model is fitted)

1. Count samples per group; record exclusions.
2. Near-duplicate arrays: Pearson correlation of each sample pair across all
   features; pairs with r > 0.995 are reported and the later GSM of each pair
   is removed.
3. Features: all probes in the matrix; no expression filter (package defaults).

## Design

- 20 repetitions. In each, samples are split within each group into training
  50%, calibration 25% and test 25% (seed = 20261209 + repetition).
- Methods, all fitted on the training part only:
  1. `pooled` panel (`fit_panel(method = "pooled")`, 10 features, defaults).
  2. `worst_group` panel (`fit_panel(method = "worst_group")`, 10 features,
     defaults).
  3. L1 logistic regression (glmnet, `cv.glmnet`, 5-fold, `lambda.1se`), all
     comparator samples pooled as class 0, unit weights.
  4. Group-reweighted L1 logistic regression: same as 3, with case weights so
     every comparator group has equal total weight and the target's total
     weight equals the comparators' total.
- Threshold: `calibrate_threshold()` on the calibration part, all comparator
  groups, `max_fpr = 0.10`, `confidence = 0.90`.
  (0.10/0.90 rather than 0.05/0.95 because the 0.05/0.95 rule needs >= 72-104
  calibration samples per group, more than the smaller groups can provide.)
  If calibration is infeasible for a repetition, that repetition is recorded
  as infeasible for every method.
- Test: `audit_specificity()` on the test part with the calibrated threshold.

## Endpoints

- **Primary**: test sensitivity at the calibrated threshold.
  Comparisons: `worst_group` vs `pooled` panel (primary), reweighted vs plain
  L1 logistic (secondary).
- Secondary: worst comparator-group test FPR; proportion of repetitions in
  which any comparator group's test FPR exceeds 0.10; per-group test AUROC;
  minimum per-group AUROC.

## Decision rule

A method is called better than its comparison only if the mean paired
difference in test sensitivity across repetitions is positive **and** the
2.5th percentile of the 20 paired differences is above 0. Otherwise the
result is reported as "no demonstrated difference". Repetitions share
samples, so the percentile is descriptive, not a formal confidence interval.

## Reporting

All group sizes, exclusions, duplicate pairs, infeasible repetitions,
per-repetition results and deviations from this protocol are reported.
