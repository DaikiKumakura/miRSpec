# Internal input checks shared by the exported functions.

.validate_labels <- function(values, name) {
    if (!is.character(values) || !length(values) ||
        anyNA(values) || any(!nzchar(trimws(values)))) {
        stop(name, " must contain non-blank strings", call. = FALSE)
    }
    invisible(values)
}

.finite_number <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value)
}

.probability <- function(value, name) {
    if (!.finite_number(value) || value <= 0 || value >= 1) {
        stop(name, " must lie strictly between 0 and 1", call. = FALSE)
    }
    invisible(value)
}

.groups <- function(group) {
    if (is.factor(group)) group <- as.character(group)
    .validate_labels(group, "group")
    split(seq_along(group), factor(group, levels = unique(group)))
}

.as_labels <- function(group) {
    if (is.factor(group)) as.character(group) else group
}

.validate_scores <- function(scores, count, name = "scores") {
    if (!is.numeric(scores) || !is.null(dim(scores)) ||
        length(scores) != count || !all(is.finite(scores))) {
        stop("supply one finite value of ", name, " per sample", call. = FALSE)
    }
    invisible(scores)
}

# Resolve the target and comparator groups observed in `group`.
.roles <- function(groups, target, comparators = NULL) {
    if (!is.character(target) || length(target) != 1L || !target %in% names(groups)) {
        stop("target must name one observed group", call. = FALSE)
    }
    if (is.null(comparators)) comparators <- setdiff(names(groups), target)
    .validate_labels(comparators, "comparators")
    if (target %in% comparators || anyDuplicated(comparators)) {
        stop("comparators must be distinct non-target groups", call. = FALSE)
    }
    missing <- setdiff(comparators, names(groups))
    if (length(missing)) {
        stop("comparator group not observed: ", missing[1L], call. = FALSE)
    }
    extra <- setdiff(names(groups), c(target, comparators))
    if (length(extra)) {
        stop("samples belong to a group that is neither target nor comparator: ",
             extra[1L], call. = FALSE)
    }
    comparators
}

# Convert expression input to a named list of numeric columns (one per feature).
.expression_columns <- function(expression) {
    if (is.data.frame(expression)) expression <- as.list(expression)
    if (is.matrix(expression)) {
        if (is.null(colnames(expression))) {
            stop("expression matrix needs feature names as column names", call. = FALSE)
        }
        expression <- stats::setNames(
            lapply(seq_len(ncol(expression)), function(i) expression[, i]),
            colnames(expression)
        )
    }
    if (!is.list(expression)) {
        stop("expression must be a matrix (samples x features), data frame or named list",
             call. = FALSE)
    }
    .validate_labels(names(expression), "feature names")
    if (anyDuplicated(names(expression))) {
        stop("feature names must be unique", call. = FALSE)
    }
    expression
}

.wilson <- function(positives, n, level) {
    if (n == 0) return(c(rate = NA_real_, lower = NA_real_, upper = NA_real_))
    z <- stats::qnorm(1 - (1 - level) / 2)
    rate <- positives / n
    denominator <- 1 + z^2 / n
    center <- (rate + z^2 / (2 * n)) / denominator
    width <- z * sqrt(rate * (1 - rate) / n + z^2 / (4 * n^2)) / denominator
    lower <- if (positives == 0) 0 else max(0, center - width)
    upper <- if (positives == n) 1 else min(1, center + width)
    c(rate = rate, lower = lower, upper = upper)
}

# Mann-Whitney AUROC with the DeLong variance and a logit-scale interval.
.auc_delong <- function(positive, negative, level) {
    m <- length(positive)
    n <- length(negative)
    if (m == 0L || n == 0L) {
        return(c(auc = NA_real_, lower = NA_real_, upper = NA_real_))
    }
    ranks <- rank(c(positive, negative), ties.method = "average")
    auc <- (sum(ranks[seq_len(m)]) - m * (m + 1) / 2) / (as.double(m) * n)
    lower <- upper <- NA_real_
    if (m >= 2L && n >= 2L) {
        rank_pos <- rank(positive, ties.method = "average")
        rank_neg <- rank(negative, ties.method = "average")
        v10 <- (ranks[seq_len(m)] - rank_pos) / n
        v01 <- 1 - (ranks[m + seq_len(n)] - rank_neg) / m
        variance <- stats::var(v10) / m + stats::var(v01) / n
        z <- stats::qnorm(1 - (1 - level) / 2)
        if (auc > 0 && auc < 1 && variance > 0) {
            logit <- stats::qlogis(auc)
            half <- z * sqrt(variance) / (auc * (1 - auc))
            lower <- stats::plogis(logit - half)
            upper <- stats::plogis(logit + half)
        } else {
            lower <- upper <- auc
        }
    }
    c(auc = auc, lower = lower, upper = upper)
}
