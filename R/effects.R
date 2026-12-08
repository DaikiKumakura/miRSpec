#' Standardized effect sizes against a common reference group
#'
#' Computes Hedges' *g* for every feature and every non-reference group,
#' using the pooled standard deviation of the two groups compared. Missing
#' values are dropped per feature and group.
#'
#' @param expression Normalized expression: a numeric matrix or data frame
#'   with samples in rows and features in columns, or a named list of
#'   numeric vectors (one per feature).
#' @param group Character vector (or factor) of group labels, one per sample.
#' @param reference Label of the common reference group.
#' @return A data frame with one row per feature and group: `feature`,
#'   `group`, `reference`, the sample sizes, `g`, its large-sample standard
#'   error `se`, and `status` (`"ok"`, `"insufficient_samples"` or
#'   `"zero_pooled_variance"`).
#' @details The standard error follows the large-sample variance used by
#'   `metafor::escalc(measure = "SMD", vtype = "LS")`. Effects are
#'   unadjusted single-cohort contrasts that assume equal variances.
#' @examples
#' cohort <- simulate_cohort(n = c(target = 30, benign = 30, control = 30), seed = 1)
#' head(estimate_effects(cohort$expression, cohort$group, reference = "control"))
#' @export
estimate_effects <- function(expression, group, reference) {
    group <- .as_labels(group)
    groups <- .groups(group)
    if (length(reference) != 1L || !reference %in% names(groups) || length(groups) < 2L) {
        stop("supply an observed reference and at least one other group", call. = FALSE)
    }
    expression <- .expression_columns(expression)
    contrasts <- setdiff(names(groups), reference)
    result <- vector("list", length(expression) * length(contrasts))
    index <- 0L
    for (feature in names(expression)) {
        values <- expression[[feature]]
        if (!is.numeric(values) || !is.null(dim(values)) ||
            length(values) != length(group) || any(is.infinite(values))) {
            stop(feature, " must contain one numeric or missing value per sample", call. = FALSE)
        }
        summaries <- lapply(groups, function(indices) {
            observed <- values[indices]
            observed <- observed[!is.na(observed)]
            n <- length(observed)
            if (n < 2L) return(c(n = n, avg = NA_real_, var = NA_real_))
            c(n = n, avg = mean(observed), var = stats::var(observed))
        })
        ref <- summaries[[reference]]
        for (label in contrasts) {
            current <- summaries[[label]]
            n <- unname(current["n"])
            n_ref <- unname(ref["n"])
            g <- se <- NA_real_
            status <- "insufficient_samples"
            if (min(n, n_ref) >= 2L) {
                df <- n + n_ref - 2
                pooled <- ((n - 1) * current[["var"]] + (n_ref - 1) * ref[["var"]]) / df
                status <- "zero_pooled_variance"
                if (pooled > 0) {
                    correction <- exp(lgamma(df / 2) - lgamma((df - 1) / 2) - log(df / 2) / 2)
                    g <- correction * (current[["avg"]] - ref[["avg"]]) / sqrt(pooled)
                    se <- sqrt(1 / n + 1 / n_ref + g^2 / (2 * (n + n_ref)))
                    status <- "ok"
                }
            }
            index <- index + 1L
            result[[index]] <- data.frame(feature = feature, group = label,
                                          reference = reference, n_group = n,
                                          n_reference = n_ref, g = g, se = se,
                                          status = status)
        }
    }
    do.call(rbind, result)
}

#' Test single-feature disease specificity
#'
#' For each feature, tests the composite hypothesis that the target group
#' differs from the reference by more than `delta_target` (in absolute
#' standardized units) **and** every comparator group differs by less than
#' `delta_other`. Small p-values support specificity.
#'
#' @param effects Output of [estimate_effects()].
#' @param target Target group label.
#' @param comparators Comparator group labels.
#' @param delta_target Minimum relevant absolute effect in the target group.
#' @param delta_other Equivalence margin for the comparator groups.
#' @return A data frame with one row per feature: `p_target` (minimum-effect
#'   test, Bonferroni over both directions), `p_comparators` (largest
#'   two one-sided equivalence p-value), `p_value` (their maximum, an
#'   intersection-union test) and `status`.
#' @details Uses normal approximations. The intersection-union combination
#'   needs no independence between contrasts, but p-values are not adjusted
#'   for the number of features screened.
#' @examples
#' cohort <- simulate_cohort(n = c(target = 60, benign = 60, control = 60), seed = 1)
#' effects <- estimate_effects(cohort$expression, cohort$group, "control")
#' spec <- estimate_specificity(effects, "target", "benign")
#' head(spec[order(spec$p_value), ])
#' @export
estimate_specificity <- function(effects, target, comparators, delta_target = 0.8,
                                 delta_other = 0.3) {
    .validate_labels(target, "target")
    .validate_labels(comparators, "comparators")
    if (length(target) != 1L || target %in% comparators || anyDuplicated(comparators)) {
        stop("comparators must be distinct non-target groups", call. = FALSE)
    }
    if (!.finite_number(delta_target) || !.finite_number(delta_other) ||
        delta_other <= 0 || delta_other >= delta_target) {
        stop("require 0 < delta_other < delta_target", call. = FALSE)
    }
    required_columns <- c("feature", "group", "reference", "g", "se")
    if (!is.data.frame(effects) || !all(required_columns %in% names(effects))) {
        stop("effects must contain feature, group, reference, g and se columns", call. = FALSE)
    }
    labels <- c(target, comparators)
    references <- unique(effects$reference)
    if (length(references) != 1L || anyNA(references) || references %in% labels) {
        stop("effects must use one common reference outside the evaluated groups", call. = FALSE)
    }
    if (anyDuplicated(effects[c("feature", "group")])) {
        stop("duplicate feature/group contrast", call. = FALSE)
    }
    by_feature <- split(seq_len(nrow(effects)),
                        factor(effects$feature, levels = unique(effects$feature)))
    result <- lapply(names(by_feature), function(feature) {
        contrasts <- effects[by_feature[[feature]], ]
        selected <- contrasts[match(labels, contrasts$group), ]
        p_target <- p_comparators <- p_value <- NA_real_
        status <- "incomplete"
        if (all(is.finite(selected$g) & is.finite(selected$se) & selected$se > 0)) {
            p_target <- min(1, 2 * stats::pnorm((abs(selected$g[1L]) - delta_target) /
                                               selected$se[1L], lower.tail = FALSE))
            p_comparators <- max(stats::pnorm((delta_other - abs(selected$g[-1L])) /
                                              selected$se[-1L], lower.tail = FALSE))
            p_value <- max(p_target, p_comparators)
            status <- "ok"
        }
        data.frame(feature = feature, target = target, p_target = p_target,
                   p_comparators = p_comparators, p_value = p_value, status = status)
    })
    do.call(rbind, result)
}
