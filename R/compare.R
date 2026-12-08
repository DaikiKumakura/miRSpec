#' Compare panel selection rules with the same cross-validation folds
#'
#' Fits every selection rule on the same training folds and reports the
#' held-out AUROC of the target against each comparator group, so that the
#' rules are compared on the worst comparator group rather than on an
#' average. Folds are stratified by group; samples that share a `block`
#' (for example a patient, an array or a batch) are kept in the same fold.
#'
#' @inheritParams fit_panel
#' @param methods Selection rules to compare (see [fit_panel()]).
#' @param folds Number of folds.
#' @param repeats Number of repetitions with different fold assignments.
#' @param block Optional vector of blocking labels, one per sample.
#' @param seed Optional random seed for reproducible folds.
#' @param ... Further arguments passed to [fit_panel()] (for example
#'   `min_mean`).
#' @return An object of class `miRSpec_comparison`: a list with `folds` (one
#'   row per repeat, fold, method and comparator group with the held-out
#'   AUROC and sample sizes) and `summary` (per method: mean and range across
#'   folds of the worst-group AUROC, and the mean AUROC for each group).
#' @examples
#' cohort <- simulate_cohort(seed = 3)
#' cmp <- compare_panels(cohort$expression, cohort$group, "cancer",
#'                       max_features = 5, folds = 3, seed = 1)
#' cmp
#' @export
compare_panels <- function(expression, group, target, comparators = NULL,
                           methods = c("pooled", "worst_group"), max_features = 10L,
                           folds = 5L, repeats = 1L, block = NULL, seed = NULL, ...) {
    group <- .as_labels(group)
    groups <- .groups(group)
    comparators <- .roles(groups, target, comparators)
    methods <- unique(methods)
    if (!length(methods) || !all(methods %in% c("pooled", "worst_group"))) {
        stop("methods must be among \"pooled\" and \"worst_group\"", call. = FALSE)
    }
    for (value in list(folds, repeats)) {
        if (!.finite_number(value) || value < 1 || value != floor(value)) {
            stop("folds and repeats must be positive integers", call. = FALSE)
        }
    }
    if (folds < 2) stop("folds must be at least 2", call. = FALSE)
    x <- .as_matrix(expression, length(group))
    if (is.null(block)) block <- seq_along(group)
    if (length(block) != length(group) || anyNA(block)) {
        stop("block must have one non-missing label per sample", call. = FALSE)
    }
    if (!is.null(seed)) {
        if (exists(".Random.seed", envir = globalenv())) {
            old_seed <- get(".Random.seed", envir = globalenv())
            on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
        }
        set.seed(seed)
    }
    rows <- list()
    for (r in seq_len(repeats)) {
        assignment <- .assign_folds(group, block, folds)
        for (k in seq_len(folds)) {
            test <- which(assignment == k)
            train <- which(assignment != k)
            if (any(table(factor(group[train], levels = names(groups))) < 2L) ||
                !target %in% group[test]) {
                next
            }
            for (method in methods) {
                panel <- fit_panel(x[train, , drop = FALSE], group[train], target, comparators,
                                   max_features = max_features, method = method, ...)
                scores <- score_panel(panel, x[test, , drop = FALSE])
                held <- group[test]
                present <- intersect(comparators, held)
                audit <- audit_specificity(scores[held %in% c(target, present)],
                                           held[held %in% c(target, present)], target, present)
                tab <- audit$table[audit$table$role == "comparator", ]
                rows[[length(rows) + 1L]] <- data.frame(
                    repeat_id = r, fold = k, method = method, group = tab$group,
                    n_target = sum(held == target), n_group = tab$n, auc = tab$auc)
            }
        }
    }
    if (!length(rows)) stop("no fold had enough samples to fit and evaluate", call. = FALSE)
    by_fold <- do.call(rbind, rows)
    summary <- do.call(rbind, lapply(methods, function(method) {
        part <- by_fold[by_fold$method == method, ]
        worst <- tapply(part$auc, paste(part$repeat_id, part$fold), min)
        per_group <- tapply(part$auc, factor(part$group, levels = comparators), mean)
        data.frame(method = method, n_folds = length(worst), mean_worst_auc = mean(worst),
                   min_worst_auc = min(worst), max_worst_auc = max(worst),
                   t(stats::setNames(per_group, paste0("mean_auc_", comparators))),
                   check.names = FALSE)
    }))
    structure(list(folds = by_fold, summary = summary, target = target,
                   comparators = comparators),
              class = "miRSpec_comparison")
}

#' @export
print.miRSpec_comparison <- function(x, ...) {
    cat(sprintf("Panel comparison: target '%s', worst-group AUROC across folds\n", x$target))
    print(x$summary, row.names = FALSE, digits = 3)
    invisible(x)
}

# Stratified fold assignment that keeps samples of one block together.
.assign_folds <- function(group, block, folds) {
    block <- as.character(block)
    first <- !duplicated(block)
    block_group <- group[first]
    names(block_group) <- block[first]
    block_fold <- integer(length(block_group))
    names(block_fold) <- names(block_group)
    offset <- 0L
    for (label in unique(block_group)) {
        ids <- names(block_group)[block_group == label]
        ids <- ids[sample.int(length(ids))]
        block_fold[ids] <- ((seq_along(ids) + offset - 1L) %% folds) + 1L
        offset <- offset + length(ids)
    }
    unname(block_fold[block])
}
