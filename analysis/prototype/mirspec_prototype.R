# Single-cohort disease specificity for normalized expression and external scores.

.validate_labels <- function(values, name) {
    if (!is.character(values) || !length(values) ||
        anyNA(values) || any(!nzchar(trimws(values)))) {
        stop(name, " must contain non-blank strings", call. = FALSE)
    }
}

.finite_number <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value)
}

.groups <- function(disease) {
    .validate_labels(disease, "disease")
    split(seq_along(disease), factor(disease, levels = unique(disease)))
}

.expression_columns <- function(expression) {
    if (!is.list(expression) && !is.matrix(expression)) {
        stop("expression must be a named list, data frame or matrix", call. = FALSE)
    }
    if (is.matrix(expression)) {
        expression <- stats::setNames(
            lapply(seq_len(ncol(expression)), function(i) expression[, i]),
            colnames(expression)
        )
    }
    .validate_labels(names(expression), "feature names")
    if (anyDuplicated(names(expression))) {
        stop("feature names must be unique", call. = FALSE)
    }
    expression
}

estimate_effects <- function(expression, disease, reference) {
    groups <- .groups(disease)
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
            length(values) != length(disease) || any(is.infinite(values))) {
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
            group <- summaries[[label]]
            n <- unname(group["n"])
            n_ref <- unname(ref["n"])
            g <- se <- NA_real_
            status <- "insufficient_samples"
            if (min(n, n_ref) >= 2L) {
                df <- n + n_ref - 2
                pooled <- ((n - 1) * group[["var"]] + (n_ref - 1) * ref[["var"]]) / df
                status <- "zero_pooled_variance"
                if (pooled > 0) {
                    correction <- exp(lgamma(df / 2) - lgamma((df - 1) / 2) - log(df / 2) / 2)
                    g <- correction * (group[["avg"]] - ref[["avg"]]) / sqrt(pooled)
                    se <- sqrt(1 / n + 1 / n_ref + g^2 / (2 * (n + n_ref)))
                    status <- "ok"
                }
            }
            index <- index + 1L
            result[[index]] <- data.frame(feature = feature, disease = label, reference = reference,
                                          n_group = n, n_reference = n_ref, g = g, se = se,
                                          status = status)
        }
    }
    do.call(rbind, result)
}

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
    required_columns <- c("feature", "disease", "reference", "g", "se")
    if (!is.data.frame(effects) || !all(required_columns %in% names(effects))) {
        stop("effects must contain feature, disease, reference, g, and se columns", call. = FALSE)
    }
    groups <- c(target, comparators)
    references <- unique(effects$reference)
    if (length(references) != 1L || anyNA(references) || references %in% groups) {
        stop("effects must use one common reference outside the evaluated groups", call. = FALSE)
    }
    if (anyDuplicated(effects[c("feature", "disease")])) {
        stop("duplicate feature/disease contrast", call. = FALSE)
    }
    by_feature <- .groups(effects$feature)
    result <- lapply(names(by_feature), function(feature) {
        contrasts <- effects[by_feature[[feature]], ]
        selected <- contrasts[match(groups, contrasts$disease), ]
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

.validate_scores <- function(scores, count) {
    if (!is.numeric(scores) || !is.null(dim(scores)) ||
        length(scores) != count || !all(is.finite(scores))) {
        stop("supply one finite score per sample", call. = FALSE)
    }
}

fit_panel <- function(expression, disease, target, negative_groups, max_features = 3L,
                      method = "worst_group") {
    groups <- .groups(disease)
    .validate_labels(negative_groups, "negative_groups")
    if (length(target) != 1L || !target %in% names(groups) ||
        anyDuplicated(negative_groups) ||
        !setequal(negative_groups, setdiff(names(groups), target)) || min(lengths(groups)) < 2L) {
        stop("training requires the target and at least two samples per specified group",
             call. = FALSE)
    }
    if (length(method) != 1L || !method %in% c("pooled", "worst_group")) {
        stop("method must be pooled or worst_group", call. = FALSE)
    }
    if (!.finite_number(max_features) || max_features < 1 || max_features != floor(max_features)) {
        stop("max_features must be a positive integer", call. = FALSE)
    }
    expression <- .expression_columns(expression)
    counts <- lengths(groups)[negative_groups]
    rows <- lapply(names(expression), function(feature) {
        values <- expression[[feature]]
        .validate_scores(values, length(disease))
        by_group <- lapply(groups, function(indices) values[indices])
        means <- vapply(by_group, mean, numeric(1L))
        scale <- sqrt(mean(vapply(by_group, stats::var, numeric(1L))))
        if (scale == 0) return(NULL)
        center <- sum(means[negative_groups] * counts / sum(counts))
        weight <- (means[[target]] - center) / scale
        differences <- (means[[target]] - means[negative_groups]) / scale
        rank_value <- if (method == "pooled") abs(weight) else max(min(differences), -max(differences))
        if (rank_value <= 0) return(NULL)
        data.frame(feature = feature, center = center, scale = scale, weight = weight,
                   rank_value = rank_value)
    })
    features <- do.call(rbind, rows)
    if (is.null(features)) stop("no features with positive ranking evidence", call. = FALSE)
    ranks <- order(-features$rank_value, seq_len(nrow(features)))
    list(method = method, features = features[head(ranks, max_features), , drop = FALSE])
}

score_panel <- function(panel, expression) {
    expression <- .expression_columns(expression)
    features <- panel$features
    missing <- setdiff(features$feature, names(expression))
    if (length(missing)) stop("missing fitted feature: ", missing[1L], call. = FALSE)
    scores <- numeric(length(expression[[features$feature[1L]]]))
    for (row in seq_len(nrow(features))) {
        values <- expression[[features$feature[row]]]
        .validate_scores(values, length(scores))
        scores <- scores + features$weight[row] * ((values - features$center[row]) / features$scale[row])
    }
    scores
}

evaluate_ranking <- function(scores, disease, target, negative_groups) {
    groups <- .groups(disease)
    .validate_scores(scores, length(disease))
    .validate_labels(negative_groups, "negative_groups")
    if (length(target) != 1L || !target %in% names(groups) ||
        anyDuplicated(negative_groups) || !setequal(negative_groups, setdiff(names(groups), target))) {
        stop("evaluation negatives must match the specified groups", call. = FALSE)
    }
    positive <- scores[groups[[target]]]
    n_target <- length(positive)
    rows <- lapply(negative_groups, function(label) {
        negative <- scores[groups[[label]]]
        n_negative <- length(negative)
        ranks <- rank(c(positive, negative), ties.method = "average")
        auc <- (sum(ranks[seq_len(n_target)]) - n_target * (n_target + 1) / 2) /
            (as.double(n_target) * n_negative)
        data.frame(disease = label, n_target = n_target, n_negative = n_negative, auc = auc)
    })
    do.call(rbind, rows)
}

calibrate_panel <- function(scores, disease, negative_groups, max_fpr = 0.05,
                            confidence = 0.95) {
    .validate_labels(negative_groups, "negative_groups")
    if (anyDuplicated(negative_groups)) {
        stop("negative_groups must be unique", call. = FALSE)
    }
    if (!.finite_number(max_fpr) || max_fpr <= 0 || max_fpr >= 1 ||
        !.finite_number(confidence) || confidence <= 0 || confidence >= 1) {
        stop("max_fpr and confidence must lie strictly between 0 and 1", call. = FALSE)
    }
    .validate_scores(scores, length(disease))
    groups <- if (length(disease)) .groups(disease) else list()
    if (length(setdiff(names(groups), negative_groups))) {
        stop("calibration samples must belong to the specified negative groups", call. = FALSE)
    }
    log_beta <- log1p(-confidence) - log(length(negative_groups))
    rows <- lapply(negative_groups, function(label) {
        indices <- groups[[label]]
        n <- length(indices)
        # Rank zero is the sentinel for an infeasible calibration.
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
        data.frame(disease = label, n = n, rank_descending = rank, threshold = cutoff,
                   status = status)
    })
    by_disease <- do.call(rbind, rows)
    threshold <- if (all(by_disease$status == "ok")) max(by_disease$threshold) else NA_real_
    list(threshold = threshold, comparison = ">", by_disease = by_disease)
}

evaluate_panel <- function(scores, disease, target, threshold, comparison = ">=",
                           negative_groups = NULL) {
    groups <- .groups(disease)
    .validate_scores(scores, length(disease))
    if (length(target) != 1L || !target %in% names(groups) ||
        length(groups) < 2L || !.finite_number(threshold)) {
        stop("supply a finite threshold, an observed target and a negative group", call. = FALSE)
    }
    if (!is.null(negative_groups)) {
        .validate_labels(negative_groups, "negative_groups")
        if (anyDuplicated(negative_groups) ||
            !setequal(negative_groups, setdiff(names(groups), target))) {
            stop("evaluation negatives must match the specified groups", call. = FALSE)
        }
    }
    if (length(comparison) != 1L || !comparison %in% c(">=", ">")) {
        stop("comparison must be >= or >", call. = FALSE)
    }
    is_positive <- if (comparison == ">") scores > threshold else scores >= threshold
    z <- 1.959963984540054
    rows <- lapply(names(groups), function(label) {
        indices <- groups[[label]]
        n <- length(indices)
        positives <- sum(is_positive[indices])
        rate <- positives / n
        denominator <- 1 + z^2 / n
        center <- (rate + z^2 / (2 * n)) / denominator
        width <- z * sqrt(rate * (1 - rate) / n + z^2 / (4 * n^2)) / denominator
        data.frame(disease = label, metric = if (label == target) "sensitivity" else "fpr",
                   n = n, positives = positives, rate = rate, lower = max(0, center - width),
                   upper = min(1, center + width))
    })
    by_disease <- do.call(rbind, rows)
    list(by_disease = by_disease, worst_fpr = max(by_disease$rate[by_disease$metric == "fpr"]))
}
