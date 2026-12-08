#' Comparator-group sample sizes for calibrating and verifying a threshold
#'
#' Answers two planning questions for each comparator group: how many
#' independent samples are needed before [calibrate_threshold()] can return
#' a threshold at all, and how many test samples are needed so that the
#' upper Wilson bound of the observed false-positive rate falls below
#' `max_fpr` when the true rate equals `expected_fpr`.
#'
#' @param max_fpr Largest acceptable false-positive rate per group.
#' @param confidence Simultaneous confidence for calibration.
#' @param n_groups Number of comparator groups controlled together.
#' @param expected_fpr Anticipated true false-positive rate on test data
#'   (must be below `max_fpr`).
#' @param level Two-sided level of the Wilson interval used for
#'   verification.
#' @return A data frame with `n_calibration` (minimum calibration samples
#'   per group; with exactly this many, the threshold is the group maximum)
#'   and `n_verification` (minimum test samples per group so that a test
#'   with `round(expected_fpr * n)` false positives has a Wilson upper bound
#'   at or below `max_fpr`).
#' @examples
#' # Two comparator groups (benign, borderline) at FPR 5%
#' plan_sample_size(max_fpr = 0.05, n_groups = 2)
#' # Ten comparator groups
#' plan_sample_size(max_fpr = 0.05, n_groups = 10, expected_fpr = 0.01)
#' @export
plan_sample_size <- function(max_fpr = 0.05, confidence = 0.95, n_groups = 1,
                             expected_fpr = max_fpr / 4, level = 0.95) {
    .probability(max_fpr, "max_fpr")
    .probability(confidence, "confidence")
    .probability(level, "level")
    if (!.finite_number(n_groups) || n_groups < 1 || n_groups != floor(n_groups)) {
        stop("n_groups must be a positive integer", call. = FALSE)
    }
    if (!.finite_number(expected_fpr) || expected_fpr < 0 || expected_fpr >= max_fpr) {
        stop("expected_fpr must lie in [0, max_fpr)", call. = FALSE)
    }
    log_beta <- log1p(-confidence) - log(n_groups)
    n_calibration <- as.integer(ceiling(log_beta / log1p(-max_fpr)))
    n <- 1L
    repeat {
        upper <- .wilson(round(expected_fpr * n), n, level)[["upper"]]
        if (upper <= max_fpr) break
        n <- n + 1L
        if (n > 1e7) stop("no feasible verification size below 1e7", call. = FALSE)
    }
    data.frame(max_fpr = max_fpr, confidence = confidence, n_groups = n_groups,
               expected_fpr = expected_fpr, n_calibration = n_calibration,
               n_verification = n)
}
