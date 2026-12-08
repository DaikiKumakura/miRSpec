#' Simulate a multi-group expression cohort with known signal
#'
#' Generates log-scale expression for a target group and several comparator
#' groups. Some features ("shared") are shifted in the target **and** in one
#' comparator group, mimicking a marker that also responds to a related
#' benign or malignant condition; others ("specific") are shifted only in
#' the target. The remaining features are noise.
#'
#' @param n Named integer vector of group sizes; the first name is the
#'   target. Defaults to a target and three comparator groups.
#' @param n_features Total number of features (at least `n_shared +
#'   n_specific`).
#' @param n_shared,n_specific Numbers of shared and target-specific features.
#' @param shared_effect Mean shift of shared features in the target and in
#'   the comparator named by `shared_with`.
#' @param specific_effect Mean shift of target-specific features.
#' @param shared_with Comparator group that shares the signal. Defaults to
#'   the second group.
#' @param seed Optional random seed.
#' @return A list with `expression` (matrix, samples by features), `group`
#'   (character vector), and `truth` (data frame of feature roles).
#' @examples
#' cohort <- simulate_cohort(seed = 1)
#' table(cohort$group)
#' head(cohort$truth)
#' @export
simulate_cohort <- function(n = c(cancer = 80, benign = 80, other_cancer = 80, healthy = 80),
                            n_features = 60L, n_shared = 5L, n_specific = 5L,
                            shared_effect = 2, specific_effect = 1, shared_with = names(n)[2L],
                            seed = NULL) {
    if (!is.numeric(n) || length(n) < 2L || is.null(names(n)) || any(n < 1) ||
        any(n != floor(n))) {
        stop("n must be a named vector of positive integer group sizes", call. = FALSE)
    }
    .validate_labels(names(n), "group names")
    if (anyDuplicated(names(n))) stop("group names must be unique", call. = FALSE)
    if (!shared_with %in% names(n)[-1L]) {
        stop("shared_with must name a comparator group", call. = FALSE)
    }
    if (n_features < n_shared + n_specific) {
        stop("n_features must be at least n_shared + n_specific", call. = FALSE)
    }
    if (!is.null(seed)) {
        if (exists(".Random.seed", envir = globalenv())) {
            old_seed <- get(".Random.seed", envir = globalenv())
            on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
        }
        set.seed(seed)
    }
    group <- rep(names(n), times = n)
    total <- length(group)
    x <- matrix(stats::rnorm(total * n_features, mean = 8), nrow = total)
    colnames(x) <- sprintf("miR-sim-%03d", seq_len(n_features))
    target <- group == names(n)[1L]
    shared <- seq_len(n_shared)
    specific <- n_shared + seq_len(n_specific)
    x[target | group == shared_with, shared] <- x[target | group == shared_with, shared] +
        shared_effect
    x[target, specific] <- x[target, specific] + specific_effect
    role <- rep("noise", n_features)
    role[shared] <- "shared"
    role[specific] <- "specific"
    list(expression = x, group = group,
         truth = data.frame(feature = colnames(x), role = role))
}
