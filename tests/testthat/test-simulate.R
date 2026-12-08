test_that("simulation is reproducible and leaves the global seed untouched", {
    set.seed(99)
    before <- .Random.seed
    a <- simulate_cohort(seed = 7)
    expect_identical(.Random.seed, before)
    b <- simulate_cohort(seed = 7)
    expect_identical(a, b)
    expect_identical(dim(a$expression), c(320L, 60L))
    expect_identical(table(a$truth$role)[["shared"]], 5L)
    expect_error(simulate_cohort(n = c(5, 5)), "named")
    expect_error(simulate_cohort(shared_with = "cancer"), "comparator")
})
