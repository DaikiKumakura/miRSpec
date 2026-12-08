source("R/mirspec.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L) {
    stop("Usage: Rscript scripts/run_panel.R INPUT OUTPUT SIZE TARGET NEGATIVE [NEGATIVE ...]",
         call. = FALSE)
}
input <- args[1L]
output_dir <- args[2L]
size <- suppressWarnings(as.numeric(args[3L]))
target <- args[4L]
negative_groups <- args[-seq_len(4L)]

widths <- utils::count.fields(input, sep = ",", quote = "\"")
widths <- widths[!is.na(widths)]
if (!length(widths) || any(widths != widths[1L])) {
    stop("every data row must match the CSV header", call. = FALSE)
}
cohort <- utils::read.csv(input, check.names = FALSE, colClasses = "character", fill = FALSE,
                         fileEncoding = "UTF-8-BOM", row.names = NULL, na.strings = NULL)
metadata <- c("sample_id", "patient_id", "split", "disease")
features <- setdiff(names(cohort), metadata)
if (anyDuplicated(names(cohort)) || any(!nzchar(trimws(names(cohort)))) ||
    !all(metadata %in% names(cohort)) || !length(features)) {
    stop("CSV requires unique named columns, the four metadata fields and features", call. = FALSE)
}
for (key in c("sample_id", "patient_id")) {
    .validate_labels(cohort[[key]], key)
    if (anyDuplicated(cohort[[key]])) stop(key, " must be unique across all splits", call. = FALSE)
}
if (anyNA(cohort$split) || !all(cohort$split %in% c("train", "calibration", "test"))) {
    stop("split must be train, calibration or test", call. = FALSE)
}
if (anyNA(cohort$disease)) stop("disease must be present for every sample", call. = FALSE)
cohort[features] <- lapply(cohort[features], function(values) suppressWarnings(as.numeric(values)))
for (feature in features) .validate_scores(cohort[[feature]], nrow(cohort))
train <- cohort[cohort$split == "train", ]
test <- cohort[cohort$split == "test", ]
calibration <- cohort[cohort$split == "calibration", ]
if (length(setdiff(calibration$disease, c(target, negative_groups)))) {
    stop("calibration contains an unexpected disease", call. = FALSE)
}
calibration <- calibration[calibration$disease != target, ]
metrics_template <- data.frame(disease = character(), metric = character(), n = integer(),
                               positives = integer(), rate = numeric(), lower = numeric(),
                               upper = numeric())

results <- lapply(c("pooled", "worst_group"), function(method) {
    model <- fit_panel(train[features], train$disease, target, negative_groups, size, method)
    scores <- score_panel(model, test[features])
    calibrated <- calibrate_panel(score_panel(model, calibration[features]),
                                  calibration$disease, negative_groups)
    ranking <- evaluate_ranking(scores, test$disease, target, negative_groups)
    metrics <- metrics_template
    sensitivity <- worst_fpr <- NA_real_
    if (is.finite(calibrated$threshold)) {
        result <- evaluate_panel(scores, test$disease, target, calibrated$threshold,
                                 calibrated$comparison, negative_groups)
        metrics <- result$by_disease
        sensitivity <- metrics$rate[metrics$metric == "sensitivity"]
        worst_fpr <- result$worst_fpr
    }
    summary <- data.frame(n_features = nrow(model$features), worst_auc = min(ranking$auc),
                          threshold = calibrated$threshold, comparison = calibrated$comparison,
                          sensitivity = sensitivity, worst_fpr = worst_fpr)
    tables <- list(features = model$features, calibration = calibrated$by_disease,
                   ranking = ranking, metrics = metrics, summary = summary)
    lapply(tables, function(table) data.frame(method = rep(method, nrow(table)), table))
})

# Requiring a new output directory protects preceding research runs.
if (!dir.create(output_dir, showWarnings = FALSE)) {
    stop("cannot create new output directory: ", output_dir, call. = FALSE)
}
for (name in names(results[[1L]])) {
    rows <- do.call(rbind, lapply(results, `[[`, name))
    utils::write.csv(rows, file.path(output_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
}
