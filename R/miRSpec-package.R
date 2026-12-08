#' miRSpec: comparator-group specificity audits for diagnostic biomarker panels
#'
#' A diagnostic score is usually summarized by one sensitivity and one
#' specificity against a pooled control group. When the controls mix
#' healthy people, benign conditions and other cancers, a single pooled
#' specificity can hide a comparator group that the test misclassifies far
#' more often. miRSpec makes every comparator group explicit:
#'
#' * [audit_specificity()] reports per-group false-positive rates and AUROC
#'   with intervals for scores from any model.
#' * [calibrate_threshold()] picks a threshold that bounds the
#'   false-positive rate in every comparator group simultaneously, or states
#'   which groups are too small.
#' * [plan_sample_size()] gives the comparator sample sizes such guarantees
#'   need.
#' * [fit_panel()], [score_panel()] and [compare_panels()] select small
#'   marker panels with pooled or comparator-aware ranking and compare them
#'   on identical folds.
#' * [estimate_effects()] and [estimate_specificity()] screen single
#'   features.
#'
#' @keywords internal
"_PACKAGE"
