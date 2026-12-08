test_that("order-statistic thresholds match the binomial rule", {
    calibration <- calibrate_threshold(1:100, rep("other", 100), "other")
    expect_s3_class(calibration, "miRSpec_threshold")
    expect_equal(calibration$threshold, 99)
    expect_identical(calibration$comparison, ">")
    expect_equal(calibration$by_group$rank_descending, 2L)
    expect_equal(calibrate_threshold(rep(1, 59), rep("other", 59))$threshold, 1)
    expect_true(is.na(calibrate_threshold(rep(1, 58), rep("other", 58))$threshold))
    expect_equal(calibrate_threshold(rep(1, 58), rep("other", 58))$by_group$n_required, 59L)
})

test_that("multiple groups use a Bonferroni split and report missing groups", {
    two <- calibrate_threshold(rep(c(2, 1), each = 72), rep(c("b", "a"), each = 72), c("a", "b"))
    expect_equal(two$threshold, 2)
    expect_true(all(two$by_group$rank_descending == 1L))
    expect_true(all(two$by_group$n_required == 72L))
    short <- calibrate_threshold(rep(1, 72), rep("other", 72), c("other", "missing"))
    expect_true(is.na(short$threshold))
    expect_identical(short$by_group$status, c("ok", "missing_group"))
    empty <- calibrate_threshold(numeric(), character(), "other")
    expect_identical(empty$by_group$status, "missing_group")
    expect_output(print(short), "need >= 72")
})

test_that("calibration validates inputs", {
    expect_error(calibrate_threshold(0.5, "target", "other"), "comparator groups")
    expect_error(calibrate_threshold(c(1, NA), c("a", "a")), "finite")
    expect_error(calibrate_threshold(1:3, rep("a", 3), max_fpr = 1), "max_fpr")
})

test_that("calibrated thresholds control the FPR in repeated sampling", {
    set.seed(11)
    exceed <- replicate(400, {
        scores <- c(stats::rnorm(150), stats::rexp(150))
        group <- rep(c("a", "b"), each = 150)
        cut <- calibrate_threshold(scores, group, max_fpr = 0.1, confidence = 0.9)$threshold
        true_a <- stats::pnorm(cut, lower.tail = FALSE)
        true_b <- stats::pexp(cut, lower.tail = FALSE)
        max(true_a, true_b) > 0.1
    })
    expect_lte(mean(exceed), 0.1 + 3 * sqrt(0.1 * 0.9 / 400))
})

test_that("target samples are dropped when target is given", {
    set.seed(3)
    s <- c(rnorm(100), rnorm(100, 3))
    g <- rep(c("benign", "cancer"), each = 100)
    thr <- calibrate_threshold(s, g, target = "cancer")
    expect_identical(thr$by_group$group, "benign")
    expect_identical(thr$threshold, calibrate_threshold(s[1:100], g[1:100])$threshold)
})
