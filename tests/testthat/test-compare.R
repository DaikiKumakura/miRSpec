test_that("comparison uses identical folds and reports worst-group AUROC", {
    cohort <- simulate_cohort(seed = 3)
    cmp <- compare_panels(cohort$expression, cohort$group, "cancer", max_features = 5,
                          folds = 3, seed = 1)
    expect_s3_class(cmp, "miRSpec_comparison")
    expect_setequal(cmp$summary$method, c("pooled", "worst_group"))
    aware <- cmp$summary$mean_worst_auc[cmp$summary$method == "worst_group"]
    pooled <- cmp$summary$mean_worst_auc[cmp$summary$method == "pooled"]
    expect_gt(aware, pooled)
    again <- compare_panels(cohort$expression, cohort$group, "cancer", max_features = 5,
                            folds = 3, seed = 1)
    expect_identical(cmp$folds, again$folds)
    expect_output(print(cmp), "worst-group")
})

test_that("blocks stay within one fold", {
    group <- rep(c("t", "c"), each = 30)
    block <- rep(seq_len(20), each = 3)
    set.seed(1)
    folds <- miRSpec:::.assign_folds(group, block, 4)
    expect_true(all(tapply(folds, block, function(f) length(unique(f))) == 1L))
    expect_error(compare_panels(cbind(a = rnorm(60)), group, "t", block = 1:3), "block")
    expect_error(compare_panels(cbind(a = rnorm(60)), group, "t", methods = "lasso"), "methods")
})
