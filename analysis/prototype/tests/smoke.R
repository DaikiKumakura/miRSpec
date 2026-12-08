source("R/mirspec.R")

n <- 200L
noise <- rep(c(-1, 1), n / 2) * sqrt((n - 1) / n)
disease <- rep(c("reference", "target", "other"), each = n)
expression <- cbind(
    specific = c(noise, noise - 2, noise),
    shared = c(noise, noise - 2, noise - 2),
    missing = c(noise, noise - 2, rep(NA_real_, n)),
    constant = rep(1, length(disease))
)
effects <- estimate_effects(expression, disease, "reference")
specificity <- estimate_specificity(effects, "target", "other")
stopifnot(
    abs(effects$g[1L] - (-1.99622839)) < 1e-7,
    effects$g[2L] == 0,
    identical(effects$status[6:8], c("insufficient_samples", rep("zero_pooled_variance", 2))),
    abs(specificity$p_value[1L] - 0.00134989803163) < 1e-12,
    specificity$p_value[2L] > 0.99,
    all(is.na(specificity$p_value[3:4])),
    all(estimate_specificity(effects, "target", c("other", "unmeasured"))$status == "incomplete")
)

profile <- evaluate_panel(c(0, 0, 0.5, 1, 0.5, 0), rep(unique(disease), each = 2),
                          "target", 0.5)
stopifnot(
    identical(profile$by_disease$rate, c(0, 1, 0.5)),
    profile$worst_fpr == 0.5,
    abs(profile$by_disease$upper[1L] - 0.657619772493347) < 1e-12,
    inherits(try(evaluate_panel(c(0, Inf), c("target", "other"), "target", 0.5),
                 silent = TRUE), "try-error")
)
cat("R smoke checks passed\n")

calibration <- calibrate_panel(1:100, rep("other", 100), "other")
panel <- evaluate_panel(c(99, 100, 98), c("target", "other", "other"), "target",
                        calibration$threshold, comparison = calibration$comparison,
                        negative_groups = "other")
short <- calibrate_panel(rep(1, 72), rep("other", 72), c("other", "missing"))
two_groups <- calibrate_panel(rep(c(2, 1), each = 72), rep(c("b", "a"), each = 72),
                              c("a", "b"))
empty <- calibrate_panel(numeric(), character(), "other")
stopifnot(
    calibration$threshold == 99,
    identical(calibration$comparison, ">"),
    calibration$by_disease$rank_descending == 2,
    panel$by_disease$positives[1L] == 0,
    panel$worst_fpr == 0.5,
    calibrate_panel(rep(1, 59), rep("other", 59), "other")$threshold == 1,
    is.na(calibrate_panel(rep(1, 58), rep("other", 58), "other")$threshold),
    is.na(short$threshold),
    identical(short$by_disease$status, c("ok", "missing_group")),
    two_groups$threshold == 2,
    all(two_groups$by_disease$rank_descending == 1),
    empty$by_disease$status == "missing_group",
    inherits(try(calibrate_panel(0.5, "target", "other"), silent = TRUE), "try-error"),
    inherits(try(evaluate_panel(c(0, 1), c("target", "other"), "target", 0.5,
                               negative_groups = c("other", "missing")), silent = TRUE),
             "try-error")
)
cat("R calibration checks passed\n")

train_labels <- rep(c("target", "benign", "borderline"), each = 2)
train <- list(shared = c(5, 7, -1, 1, 5, 7), consistent = c(-3, -1, -1, 1, -1, 1))
negatives <- c("benign", "borderline")
baseline <- fit_panel(train, train_labels, "target", negatives, 1, "pooled")
model <- fit_panel(train, train_labels, "target", negatives, 1)
ranking <- evaluate_ranking(c(1, 2, 0, 1, 1, 2), train_labels, "target", negatives)
stopifnot(
    baseline$features$feature == "shared",
    model$features$feature == "consistent",
    isTRUE(all.equal(score_panel(model, list(consistent = c(0, -1))), c(0, 1))),
    identical(ranking$auc, c(0.875, 0.5))
)
cat("R panel and ranking checks passed\n")
