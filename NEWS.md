# miRSpec (development version)

# miRSpec 0.1.0

* First release.
* `audit_specificity()`: per-comparator-group false-positive rates (Wilson
  intervals) and AUROC (DeLong intervals) for scores from any model, with
  flags, `print()`, `plot()` and `as.data.frame()` methods.
* `calibrate_threshold()`: threshold bounding the false-positive rate in all
  comparator groups simultaneously (order-statistic rule, Bonferroni over
  groups), reporting groups that are too small.
* `plan_sample_size()`: comparator sample sizes for calibration and
  verification.
* `fit_panel()`, `score_panel()`, `compare_panels()`: pooled and
  comparator-aware ("worst_group") panel selection compared on identical,
  optionally blocked, cross-validation folds.
* `estimate_effects()`, `estimate_specificity()`: single-feature effect sizes
  and specificity tests.
* `simulate_cohort()`: multi-group cohorts with known shared and specific
  signal.
