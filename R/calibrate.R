#' Threshold that bounds the false-positive rate in every comparator group
#'
#' Chooses a score threshold from independent calibration samples of the
#' comparator (non-target) groups so that, with probability at least
#' `confidence` over the draw of calibration samples, the population
#' false-positive rate is at most `max_fpr` **in every group simultaneously**.
#' Samples are called positive when their score is strictly above the
#' threshold.
#'
#' @param scores Numeric scores from a fixed model; higher means more
#'   target-like.
#' @param group Group label of each calibration sample. Every sample must
#'   belong to one of `comparators` (after removing `target`).
#' @param comparators Comparator groups that must all be controlled.
#'   Defaults to the observed groups other than `target`.
#' @param target Optional target label. Samples of this group are dropped
#'   before calibration, so a full calibration set can be passed. Without
#'   it, every group in `group` is treated as a comparator.
#' @param max_fpr Largest acceptable false-positive rate per group.
#' @param confidence Probability that the bound holds for all groups.
#' @return An object of class `miRSpec_threshold`: a list with `threshold`
#'   (`NA` when any group is missing or too small), `comparison` (`">"`),
#'   the settings, and `by_group`, a data frame with each group's sample
#'   size, the minimum size needed (`n_required`), the descending rank used,
#'   its threshold candidate and a `status`.
#' @details The failure probability `1 - confidence` is split equally across
#'   the `G` groups (Bonferroni). In each group of size `n`, the threshold
#'   candidate is the `(j + 1)`-th largest score, where `j` is the largest
#'   integer with `P(Binomial(n, max_fpr) <= j) <= (1 - confidence) / G`
#'   (the order-statistic rule of Tong, Feng and Li, 2018). The common
#'   threshold is the largest candidate. The guarantee assumes calibration
#'   and future comparator samples are independent and identically
#'   distributed within each group, and that the model was fixed without
#'   using the calibration samples. No independence between groups is needed.
#'
#'   When `threshold` is `NA`, options are: collect more samples in the
#'   groups marked `insufficient_samples` (see [plan_sample_size()]); relax
#'   `max_fpr` or `confidence`; or merge comparator groups that share a
#'   clinical decision (the bound then holds for the merged group only).
#' @references Tong X, Feng Y, Li JJ (2018). Neyman-Pearson classification
#'   algorithms and NP receiver operating characteristics. *Science
#'   Advances* 4(2):eaao1659. \doi{10.1126/sciadv.aao1659}
#' @seealso [plan_sample_size()] for the sizes needed before collecting
#'   samples, [audit_specificity()] to evaluate the threshold on test data.
#' @examples
#' set.seed(1)
#' scores <- c(rnorm(80), rnorm(80, 0.5))
#' group <- rep(c("benign", "other_cancer"), each = 80)
#' calibrate_threshold(scores, group, max_fpr = 0.05)
#' @export
calibrate_threshold <- function(scores, group, comparators = NULL, max_fpr = 0.05,
                                confidence = 0.95, target = NULL) {
    group <- .as_labels(group)
    .validate_scores(scores, length(group))
    if (!is.null(target)) {
        keep <- group != target
        scores <- scores[keep]
        group <- group[keep]
    }
    if (is.null(comparators)) comparators <- unique(group)
    comparators <- .as_labels(comparators)
    .validate_labels(comparators, "comparators")
    if (anyDuplicated(comparators)) stop("comparators must be unique", call. = FALSE)
    .probability(max_fpr, "max_fpr")
    .probability(confidence, "confidence")
    .validate_scores(scores, length(group))
    groups <- if (length(group)) .groups(group) else list()
    extra <- setdiff(names(groups), comparators)
    if (length(extra)) {
        stop("calibration samples must belong to the comparator groups; found ", extra[1L],
             call. = FALSE)
    }
    log_beta <- log1p(-confidence) - log(length(comparators))
    n_required <- as.integer(ceiling(log_beta / log1p(-max_fpr)))
    rows <- lapply(comparators, function(label) {
        indices <- groups[[label]]
        n <- length(indices)
        # Largest rank r with P(Binomial(n, max_fpr) <= r - 1) <= beta; 0 = infeasible.
        low <- 0
        high <- n + 1
        while (high - low > 1) {
            middle <- floor((high + low) / 2)
            if (stats::pbinom(middle - 1, n, max_fpr, log.p = TRUE) <= log_beta) {
                low <- middle
            } else {
                high <- middle
            }
        }
        rank <- NA_integer_
        cutoff <- NA_real_
        status <- if (n > 0) "insufficient_samples" else "missing_group"
        if (low > 0) {
            rank <- as.integer(low)
            cutoff <- sort(scores[indices], decreasing = TRUE)[rank]
            status <- "ok"
        }
        data.frame(group = label, n = n, n_required = n_required, rank_descending = rank,
                   threshold = cutoff, status = status)
    })
    by_group <- do.call(rbind, rows)
    threshold <- if (all(by_group$status == "ok")) max(by_group$threshold) else NA_real_
    structure(list(threshold = threshold, comparison = ">", max_fpr = max_fpr,
                   confidence = confidence, by_group = by_group),
              class = "miRSpec_threshold")
}

#' @export
print.miRSpec_threshold <- function(x, ...) {
    cat(sprintf("Threshold bounding FPR <= %g in all %d comparator groups (confidence %g)\n",
                x$max_fpr, nrow(x$by_group), x$confidence))
    if (is.na(x$threshold)) {
        short <- x$by_group[x$by_group$status != "ok", ]
        cat("  Not available. Groups below the required size:\n")
        for (i in seq_len(nrow(short))) {
            cat(sprintf("    %s: n = %d, need >= %d\n", short$group[i], short$n[i],
                        short$n_required[i]))
        }
    } else {
        cat(sprintf("  Call positive when score > %.6g\n", x$threshold))
    }
    print(x$by_group, row.names = FALSE)
    invisible(x)
}
