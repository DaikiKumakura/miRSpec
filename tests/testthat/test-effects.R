test_that("Hedges' g, statuses and specificity p-values match reference values", {
    n <- 200L
    noise <- rep(c(-1, 1), n / 2) * sqrt((n - 1) / n)
    group <- rep(c("reference", "target", "other"), each = n)
    expression <- cbind(
        specific = c(noise, noise - 2, noise),
        shared = c(noise, noise - 2, noise - 2),
        missing = c(noise, noise - 2, rep(NA_real_, n)),
        constant = rep(1, length(group))
    )
    effects <- estimate_effects(expression, group, "reference")
    expect_equal(effects$g[1L], -1.99622839, tolerance = 1e-7)
    expect_equal(effects$g[2L], 0)
    expect_identical(effects$status[6:8],
                     c("insufficient_samples", rep("zero_pooled_variance", 2)))
    spec <- estimate_specificity(effects, "target", "other")
    expect_equal(spec$p_value[1L], 0.00134989803163, tolerance = 1e-10)
    expect_gt(spec$p_value[2L], 0.99)
    expect_true(all(is.na(spec$p_value[3:4])))
    incomplete <- estimate_specificity(effects, "target", c("other", "unmeasured"))
    expect_true(all(incomplete$status == "incomplete"))
})

test_that("effect inputs are validated", {
    expect_error(estimate_effects(cbind(a = 1:4), c("x", "x", "y", "y"), "z"), "reference")
    expect_error(estimate_effects(cbind(a = c(1, Inf, 2, 3)), c("x", "x", "y", "y"), "x"),
                 "numeric")
    effects <- estimate_effects(cbind(a = c(1, 2, 3, 5, 4, 6)), rep(c("r", "t", "o"), each = 2),
                                "r")
    expect_error(estimate_specificity(effects, "t", "o", delta_target = 0.2, delta_other = 0.3),
                 "delta_other")
    expect_error(estimate_specificity(effects, "t", "t"), "distinct")
})
