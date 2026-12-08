test_that("calibration sizes reproduce the known minima", {
    expect_equal(plan_sample_size(0.05, 0.95, 1)$n_calibration, 59L)
    expect_equal(plan_sample_size(0.05, 0.95, 2)$n_calibration, 72L)
    expect_equal(plan_sample_size(0.05, 0.95, 10)$n_calibration, 104L)
})

test_that("verification size gives a Wilson upper bound at or below max_fpr", {
    plan <- plan_sample_size(0.05, expected_fpr = 0)
    expect_equal(plan$n_verification, 73L)
    n <- plan_sample_size(0.05, expected_fpr = 0.01)$n_verification
    upper <- function(x, n) miRSpec:::.wilson(x, n, 0.95)[["upper"]]
    expect_lte(upper(round(0.01 * n), n), 0.05)
    expect_gt(upper(round(0.01 * (n - 1)), n - 1), 0.05)
    expect_error(plan_sample_size(0.05, expected_fpr = 0.06), "expected_fpr")
})
