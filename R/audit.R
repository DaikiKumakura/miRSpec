#' Audit a diagnostic score against every comparator group
#'
#' Reports, for each comparator (non-target) group separately, how well a
#' score separates the target group from it (AUROC with a DeLong interval)
#' and, when a threshold is given, the false-positive rate in that group
#' with a Wilson interval. A single pooled specificity can hide one
#' comparator group that is falsely called positive far more often than the
#' others; this audit makes that group visible.
#'
#' @param scores Numeric scores from any model, one per sample; higher means
#'   more target-like. Use scores on samples that were not used to fit the
#'   model.
#' @param group Group label of each sample (character or factor).
#' @param target Label of the target (case) group.
#' @param comparators Comparator groups to audit. Defaults to all observed
#'   non-target groups.
#' @param threshold Optional score threshold, for example from
#'   [calibrate_threshold()] (an object of class `miRSpec_threshold` is
#'   accepted). Without it, only rank-based metrics are reported.
#' @param comparison `">"` (default) or `">="`: how scores are compared with
#'   the threshold. Ignored when `threshold` is a `miRSpec_threshold`.
#' @param max_fpr False-positive rate each comparator group should not
#'   exceed; used to flag groups and to report calibration feasibility.
#' @param confidence Simultaneous confidence used for the feasibility
#'   check (see [calibrate_threshold()]).
#' @param level Level of the per-group confidence intervals.
#' @return An object of class `miRSpec_audit`: a list with `table` (one row
#'   per group: role, `n`, `auc` with `auc_lower`/`auc_upper` for each
#'   comparator, and at the threshold `positives`, `rate` (sensitivity for
#'   the target, false-positive rate otherwise), `lower`, `upper` and a
#'   `flag`), `worst` (the comparator with the highest observed
#'   false-positive rate, or the lowest AUROC when no threshold is given),
#'   `n_required` (calibration samples per group needed to bound all
#'   groups) and the settings. Use `as.data.frame()` to extract the table and
#'   `plot()` to draw it.
#' @details Flags: `"fpr_above_max"` when the observed false-positive rate
#'   exceeds `max_fpr`; `"fpr_upper_above_max"` when only the upper interval
#'   bound does (the data cannot show the rate is acceptable);
#'   `"auc_ci_includes_0.5"` when the AUROC interval includes chance;
#'   `"too_few_to_calibrate"` when the group is smaller than the size needed
#'   by [calibrate_threshold()] (shown only when `threshold` is not a
#'   calibration object, i.e. when these data might be used to calibrate).
#'   A group with zero false positives can still be flagged
#'   `"fpr_upper_above_max"`: with few samples, zero errors does not show the
#'   rate is below `max_fpr`. If `threshold` is a calibration that failed,
#'   a warning is given and only rank-based metrics are reported. Intervals are per group and not adjusted for
#'   multiplicity.
#' @examples
#' cohort <- simulate_cohort(seed = 42)
#' fit <- fit_panel(cohort$expression, cohort$group, target = "cancer",
#'                  method = "pooled")
#' test <- simulate_cohort(seed = 43)
#' scores <- score_panel(fit, test$expression)
#' audit <- audit_specificity(scores, test$group, target = "cancer",
#'                            threshold = stats::quantile(scores, 0.8))
#' audit
#' @export
audit_specificity <- function(scores, group, target, comparators = NULL, threshold = NULL,
                              comparison = ">", max_fpr = 0.05, confidence = 0.95,
                              level = 0.95) {
    group <- .as_labels(group)
    groups <- .groups(group)
    .validate_scores(scores, length(group))
    comparators <- .roles(groups, target, comparators)
    .probability(max_fpr, "max_fpr")
    .probability(confidence, "confidence")
    .probability(level, "level")
    calibrated <- inherits(threshold, "miRSpec_threshold")
    if (calibrated) {
        comparison <- threshold$comparison
        by_group <- threshold$by_group
        threshold <- threshold$threshold
        if (is.na(threshold)) {
            small <- by_group$group[by_group$status != "ok"]
            warning("calibration did not produce a threshold (too few samples in: ",
                    paste(small, collapse = ", "), "); reporting rank-based metrics only. ",
                    "See ?calibrate_threshold for options.", call. = FALSE)
            threshold <- NULL
        }
    }
    if (!is.null(threshold)) {
        threshold <- unname(threshold)
        if (!.finite_number(threshold)) stop("threshold must be one finite number", call. = FALSE)
    }
    if (length(comparison) != 1L || !comparison %in% c(">", ">=")) {
        stop("comparison must be \">\" or \">=\"", call. = FALSE)
    }
    log_beta <- log1p(-confidence) - log(length(comparators))
    n_required <- as.integer(ceiling(log_beta / log1p(-max_fpr)))
    positive <- scores[groups[[target]]]
    is_positive <- if (is.null(threshold)) NULL else
        if (comparison == ">") scores > threshold else scores >= threshold
    rows <- lapply(c(target, comparators), function(label) {
        indices <- groups[[label]]
        n <- length(indices)
        is_target <- label == target
        auc <- if (is_target) c(auc = NA_real_, lower = NA_real_, upper = NA_real_) else
            .auc_delong(positive, scores[indices], level)
        rate <- c(rate = NA_real_, lower = NA_real_, upper = NA_real_)
        positives <- NA_integer_
        if (!is.null(is_positive)) {
            positives <- sum(is_positive[indices])
            rate <- .wilson(positives, n, level)
        }
        flags <- character()
        if (!is_target) {
            if (!is.na(rate[["rate"]]) && rate[["rate"]] > max_fpr) {
                flags <- c(flags, "fpr_above_max")
            } else if (!is.na(rate[["upper"]]) && rate[["upper"]] > max_fpr) {
                flags <- c(flags, "fpr_upper_above_max")
            }
            if (!is.na(auc[["lower"]]) && auc[["lower"]] <= 0.5 && auc[["upper"]] >= 0.5) {
                flags <- c(flags, "auc_ci_includes_0.5")
            }
            if (!calibrated && n < n_required) flags <- c(flags, "too_few_to_calibrate")
        }
        data.frame(group = label, role = if (is_target) "target" else "comparator", n = n,
                   auc = auc[["auc"]], auc_lower = auc[["lower"]], auc_upper = auc[["upper"]],
                   positives = positives,
                   metric = if (is.null(threshold)) NA_character_ else
                       if (is_target) "sensitivity" else "fpr",
                   rate = rate[["rate"]], lower = rate[["lower"]], upper = rate[["upper"]],
                   flag = paste(flags, collapse = ";"))
    })
    table <- do.call(rbind, rows)
    comparator_rows <- table[table$role == "comparator", ]
    worst <- if (is.null(threshold)) {
        comparator_rows$group[which.min(comparator_rows$auc)]
    } else {
        comparator_rows$group[which.max(comparator_rows$rate)]
    }
    structure(list(table = table, worst = worst, target = target, threshold = threshold,
                   comparison = comparison, max_fpr = max_fpr, confidence = confidence,
                   level = level, n_required = n_required),
              class = "miRSpec_audit")
}

#' @export
as.data.frame.miRSpec_audit <- function(x, ...) x$table

#' @export
print.miRSpec_audit <- function(x, digits = 3, ...) {
    tab <- x$table
    cat(sprintf("Specificity audit: target '%s' vs %d comparator group(s)\n", x$target,
                sum(tab$role == "comparator")))
    if (is.null(x$threshold)) {
        cat("  No threshold supplied: rank-based metrics only.\n")
    } else {
        cat(sprintf("  Positive when score %s %.6g; per-group FPR limit %g\n", x$comparison,
                    x$threshold, x$max_fpr))
    }
    shown <- data.frame(group = tab$group, n = tab$n,
                        AUROC = .interval(tab$auc, tab$auc_lower, tab$auc_upper, digits),
                        rate = ifelse(is.na(tab$metric), "",
                                      paste0(tab$metric, " ",
                                             .interval(tab$rate, tab$lower, tab$upper, digits))),
                        flag = tab$flag)
    if (is.null(x$threshold)) shown$rate <- NULL
    print(shown, row.names = FALSE, right = FALSE)
    if (length(x$worst)) {
        cat(sprintf("  Worst comparator: %s\n", x$worst))
    }
    small <- tab$group[tab$role == "comparator" & tab$n < x$n_required]
    if (length(small)) {
        cat(sprintf(paste0("  Too few samples to calibrate FPR <= %g at confidence %g ",
                           "(need >= %d per group): %s\n"),
                    x$max_fpr, x$confidence, x$n_required, paste(small, collapse = ", ")))
    }
    invisible(x)
}

.interval <- function(estimate, lower, upper, digits) {
    fmt <- function(v) formatC(v, format = "f", digits = digits)
    ifelse(is.na(estimate), "",
           ifelse(is.na(lower), fmt(estimate),
                  paste0(fmt(estimate), " [", fmt(lower), ", ", fmt(upper), "]")))
}

#' Plot a specificity audit
#'
#' Draws one row per comparator group: the false-positive rate with its
#' interval when the audit has a threshold, otherwise the AUROC with its
#' interval. The reference line marks `max_fpr` (or chance, 0.5).
#'
#' @param x A `miRSpec_audit` object.
#' @param ... Further graphical parameters passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @examples
#' cohort <- simulate_cohort(seed = 42)
#' fit <- fit_panel(cohort$expression, cohort$group, target = "cancer")
#' test <- simulate_cohort(seed = 43)
#' plot(audit_specificity(score_panel(fit, test$expression), test$group, "cancer"))
#' @export
plot.miRSpec_audit <- function(x, ...) {
    tab <- x$table[x$table$role == "comparator", ]
    use_rate <- !is.null(x$threshold)
    est <- if (use_rate) tab$rate else tab$auc
    lo <- if (use_rate) tab$lower else tab$auc_lower
    hi <- if (use_rate) tab$upper else tab$auc_upper
    lo[is.na(lo)] <- est[is.na(lo)]
    hi[is.na(hi)] <- est[is.na(hi)]
    reference <- if (use_rate) x$max_fpr else 0.5
    k <- nrow(tab)
    old <- graphics::par(mar = c(4, max(6, max(nchar(tab$group)) * 0.6), 2, 1))
    on.exit(graphics::par(old))
    graphics::plot(est, seq_len(k), xlim = range(c(0, 1, lo, hi)), ylim = c(0.5, k + 0.5),
                   yaxt = "n", pch = 19,
                   xlab = if (use_rate) "False-positive rate" else "AUROC (target vs group)",
                   ylab = "", main = sprintf("Target: %s", x$target), ...)
    graphics::segments(lo, seq_len(k), hi, seq_len(k))
    graphics::axis(2, at = seq_len(k), labels = tab$group, las = 1)
    graphics::abline(v = reference, lty = 2)
    invisible(x)
}
