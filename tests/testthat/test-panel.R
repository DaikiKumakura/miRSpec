test_that("worst-group ranking avoids features shared with one comparator", {
    labels <- rep(c("target", "benign", "borderline"), each = 2)
    train <- list(shared = c(5, 7, -1, 1, 5, 7), consistent = c(-3, -1, -1, 1, -1, 1))
    pooled <- fit_panel(train, labels, "target", max_features = 1, method = "pooled",
                        variance_offset = 0)
    aware <- fit_panel(train, labels, "target", max_features = 1, variance_offset = 0)
    expect_identical(pooled$features$feature, "shared")
    expect_identical(aware$features$feature, "consistent")
    expect_equal(score_panel(aware, list(consistent = c(0, -1))), c(0, 1))
    expect_output(print(aware), "worst_group")
})

test_that("panels on simulated data recover specific features", {
    cohort <- simulate_cohort(seed = 1)
    aware <- fit_panel(cohort$expression, cohort$group, "cancer", max_features = 5)
    pooled <- fit_panel(cohort$expression, cohort$group, "cancer", max_features = 5,
                        method = "pooled")
    role <- stats::setNames(cohort$truth$role, cohort$truth$feature)
    expect_true(all(role[aware$features$feature] == "specific"))
    expect_true(any(role[pooled$features$feature] == "shared"))
})

test_that("variance offset, expression filter and correlation pruning work", {
    set.seed(4)
    n <- 40
    group <- rep(c("t", "c"), each = n / 2)
    x <- cbind(low = c(rnorm(20, 0.3, 0.01), rnorm(20, 0.28, 0.01)),
               high = c(rnorm(20, 10.5, 1), rnorm(20, 9.5, 1)))
    x <- cbind(x, high_copy = x[, "high"] + rnorm(n, sd = 0.01))
    plain <- fit_panel(x, group, "t", max_features = 1, variance_offset = 0)
    expect_identical(plain$features$feature, "low")
    moderated <- fit_panel(x, group, "t", max_features = 1, variance_offset = "median")
    expect_true(moderated$features$feature %in% c("high", "high_copy"))
    filtered <- fit_panel(x, group, "t", max_features = 3, min_mean = 1,
                          max_correlation = 0.9)
    expect_false("low" %in% filtered$features$feature)
    expect_equal(nrow(filtered$features), 1L)
    unpruned <- fit_panel(x, group, "t", max_features = 3, min_mean = 1)
    expect_equal(nrow(unpruned$features), 2L)
})

test_that("panel inputs are validated", {
    x <- cbind(a = 1:6 + 0)
    g <- rep(c("t", "c"), each = 3)
    expect_error(fit_panel(x, g, "z"), "target")
    expect_error(fit_panel(x, g, "t", max_features = 0), "positive integer")
    expect_error(fit_panel(cbind(a = c(1, NA, 3, 4, 5, 6)), g, "t"), "finite")
    expect_error(fit_panel(x, c("t", "c", "c", "c", "c", "c"), "t"), "two samples")
    panel <- fit_panel(cbind(a = c(5, 6, 7, 1, 2, 3)), g, "t")
    expect_error(score_panel(panel, list(b = 1)), "missing fitted feature")
    expect_error(score_panel(list(), list(a = 1)), "fit_panel")
})
