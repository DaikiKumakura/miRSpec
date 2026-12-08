#' Select a small marker panel that is aware of comparator groups
#'
#' Ranks features on training data and keeps up to `max_features` of them.
#' `method = "pooled"` ranks by the difference between the target and all
#' comparator samples pooled together, the usual approach. `method =
#' "worst_group"` ranks by the smallest target-vs-group difference in a
#' consistent direction, so a feature that does not separate the target
#' from even one comparator group is not selected.
#'
#' @param expression Training expression matrix (samples in rows, features
#'   in columns), data frame, or named list of numeric vectors. Values must
#'   be finite.
#' @param group Group label of each training sample.
#' @param target Target group label.
#' @param comparators Comparator groups. Defaults to all non-target groups.
#' @param max_features Maximum panel size.
#' @param method `"worst_group"` or `"pooled"`.
#' @param min_mean Optional minimum overall mean expression; features below
#'   it are not considered. Useful to drop probes at background level.
#' @param variance_offset Value added to every feature's within-group
#'   variance before standardizing. `0` (default) gives plain standardized
#'   differences; `"median"` adds the median variance across features, which
#'   stops near-constant, low-expression features from dominating at some
#'   cost in discrimination when such features are informative.
#' @param max_correlation Features whose absolute training correlation with
#'   an already selected feature exceeds this value are skipped. The
#'   default `1` keeps all features.
#' @return An object of class `miRSpec_panel`: a list with `method`,
#'   `target`, `comparators` and `features`, a data frame with the selected
#'   features in rank order and their `center`, `scale`, `weight` and
#'   `rank_value`.
#' @details Group means and variances are computed per group; the variance
#'   is the unweighted mean of the group variances, so a large group does not
#'   dominate. The score of a sample is `sum(weight * (x - center) / scale)`
#'   with `weight = (mean_target - center) / scale` and `center` the
#'   size-weighted comparator mean. The ranking is univariate; compare with a
#'   multivariable model when features are strongly correlated.
#' @examples
#' cohort <- simulate_cohort(seed = 1)
#' pooled <- fit_panel(cohort$expression, cohort$group, "cancer", method = "pooled")
#' aware <- fit_panel(cohort$expression, cohort$group, "cancer", method = "worst_group")
#' pooled$features$feature
#' aware$features$feature
#' @export
fit_panel <- function(expression, group, target, comparators = NULL, max_features = 10L,
                      method = c("worst_group", "pooled"), min_mean = NULL,
                      variance_offset = 0, max_correlation = 1) {
    group <- .as_labels(group)
    groups <- .groups(group)
    comparators <- .roles(groups, target, comparators)
    method <- match.arg(method)
    if (any(lengths(groups) < 2L)) {
        stop("training requires at least two samples per group", call. = FALSE)
    }
    if (!.finite_number(max_features) || max_features < 1 || max_features != floor(max_features)) {
        stop("max_features must be a positive integer", call. = FALSE)
    }
    if (!.finite_number(max_correlation) || max_correlation <= 0 || max_correlation > 1) {
        stop("max_correlation must lie in (0, 1]", call. = FALSE)
    }
    x <- .as_matrix(expression, length(group))
    labels <- c(target, comparators)
    means <- vapply(groups[labels], function(i) colMeans(x[i, , drop = FALSE]),
                    numeric(ncol(x)))
    variances <- vapply(groups[labels], function(i) .col_vars(x[i, , drop = FALSE]),
                        numeric(ncol(x)))
    if (!is.matrix(means)) {
        means <- matrix(means, nrow = 1L, dimnames = list(colnames(x), labels))
        variances <- matrix(variances, nrow = 1L, dimnames = list(colnames(x), labels))
    }
    within <- rowMeans(variances)
    offset <- if (identical(variance_offset, "median")) {
        stats::median(within[within > 0])
    } else if (.finite_number(variance_offset) && variance_offset >= 0) {
        variance_offset
    } else {
        stop("variance_offset must be \"median\" or a non-negative number", call. = FALSE)
    }
    if (!is.finite(offset)) offset <- 0
    scale <- sqrt(within + offset)
    counts <- lengths(groups)[comparators]
    center <- as.vector(means[, comparators, drop = FALSE] %*% (counts / sum(counts)))
    weight <- (means[, target] - center) / scale
    differences <- (means[, target] - means[, comparators, drop = FALSE]) / scale
    rank_value <- if (method == "pooled") {
        abs(weight)
    } else {
        pmax(apply(differences, 1L, min), -apply(differences, 1L, max))
    }
    eligible <- scale > 0 & rank_value > 0
    if (!is.null(min_mean)) {
        if (!.finite_number(min_mean)) stop("min_mean must be one finite number", call. = FALSE)
        eligible <- eligible & colMeans(x) >= min_mean
    }
    candidates <- which(eligible)
    if (!length(candidates)) stop("no features with positive ranking evidence", call. = FALSE)
    candidates <- candidates[order(-rank_value[candidates], candidates)]
    chosen <- integer()
    for (j in candidates) {
        if (length(chosen) >= max_features) break
        if (max_correlation < 1 && length(chosen)) {
            r <- suppressWarnings(abs(stats::cor(x[, j], x[, chosen, drop = FALSE])))
            if (any(r > max_correlation, na.rm = TRUE)) next
        }
        chosen <- c(chosen, j)
    }
    features <- data.frame(feature = colnames(x)[chosen], center = center[chosen],
                           scale = scale[chosen], weight = weight[chosen],
                           rank_value = rank_value[chosen])
    rownames(features) <- NULL
    structure(list(method = method, target = target, comparators = comparators,
                   features = features),
              class = "miRSpec_panel")
}

#' @export
print.miRSpec_panel <- function(x, ...) {
    cat(sprintf("miRSpec panel (%s): target '%s' vs %s\n", x$method, x$target,
                paste(x$comparators, collapse = ", ")))
    print(x$features, row.names = FALSE, digits = 3)
    invisible(x)
}

#' Score samples with a fitted panel
#'
#' @param panel A `miRSpec_panel` from [fit_panel()].
#' @param expression Expression data for new samples, with the same feature
#'   names as in training (other features are ignored).
#' @return A numeric vector of scores, one per sample; higher means more
#'   target-like.
#' @examples
#' cohort <- simulate_cohort(seed = 1)
#' panel <- fit_panel(cohort$expression, cohort$group, "cancer")
#' head(score_panel(panel, simulate_cohort(seed = 2)$expression))
#' @export
score_panel <- function(panel, expression) {
    if (!inherits(panel, "miRSpec_panel")) stop("panel must come from fit_panel()", call. = FALSE)
    columns <- .expression_columns(expression)
    features <- panel$features
    missing <- setdiff(features$feature, names(columns))
    if (length(missing)) stop("missing fitted feature: ", missing[1L], call. = FALSE)
    n <- length(columns[[features$feature[1L]]])
    scores <- numeric(n)
    for (row in seq_len(nrow(features))) {
        values <- columns[[features$feature[row]]]
        .validate_scores(values, n, "expression")
        scores <- scores + features$weight[row] *
            ((values - features$center[row]) / features$scale[row])
    }
    scores
}

.as_matrix <- function(expression, n) {
    if (is.matrix(expression) && is.numeric(expression)) {
        x <- expression
        if (is.null(colnames(x))) {
            stop("expression matrix needs feature names as column names", call. = FALSE)
        }
        .validate_labels(colnames(x), "feature names")
        if (anyDuplicated(colnames(x))) stop("feature names must be unique", call. = FALSE)
    } else {
        columns <- .expression_columns(expression)
        lens <- lengths(columns)
        if (any(lens != n) || !all(vapply(columns, is.numeric, logical(1L)))) {
            stop("every feature must have one numeric value per sample", call. = FALSE)
        }
        x <- matrix(unlist(columns, use.names = FALSE), nrow = n,
                    dimnames = list(NULL, names(columns)))
    }
    if (nrow(x) != n) stop("expression must have one row per sample", call. = FALSE)
    if (!all(is.finite(x))) stop("expression must be finite", call. = FALSE)
    x
}

.col_vars <- function(x) {
    n <- nrow(x)
    centered <- sweep(x, 2L, colMeans(x))
    colSums(centered^2) / (n - 1)
}
