# miRSpec 0.1.1

Usability fixes found by a first-time-user test:

* `calibrate_threshold()` gains `target`: a full calibration set can be passed
  and target samples are dropped (previously they were silently treated as a
  comparator group). The help page lists options when no threshold is
  feasible.
* `audit_specificity()` with a failed calibration now warns and reports
  rank-based metrics instead of stopping.
* The `too_few_to_calibrate` flag is no longer shown when the audit uses a
  calibration object.
* Wilson intervals return exactly 0 / 1 at the boundaries.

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
