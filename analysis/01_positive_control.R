# Positive control (pre-specified): GSE106817 ovarian cancer vs non-cancer.
# Pass criterion: mean held-out AUROC >= 0.97 (published ~0.99, Yokoi et al. 2018).
# Run from the repository root: Rscript analysis/01_positive_control.R
pkgload::load_all(quiet = TRUE)
source("analysis/R/read_geo.R")
geo <- read_series_matrix("data/raw/GSE106817_series_matrix.txt.gz")
desc <- geo$field("!Sample_description")
diagnosis <- desc[[1L]]
chip <- sub("_Cell[0-9]+$", "", desc[[2L]])
keep <- diagnosis %in% c("Ovarian Cancer", "non-Cancer")
x <- geo$expression[keep, ]
group <- ifelse(diagnosis[keep] == "Ovarian Cancer", "ovarian_cancer", "non_cancer")
cat("Samples:", table(group), "\n")
cmp <- compare_panels(x, group, "ovarian_cancer", methods = "pooled", max_features = 10,
                      folds = 5, repeats = 2, block = chip[keep], seed = 20261209)
print(cmp)
auc <- cmp$summary$mean_worst_auc
cat(sprintf("Positive control mean AUROC = %.4f -> %s\n", auc,
            if (auc >= 0.97) "PASS" else "FAIL"))
dir.create("analysis/outputs", showWarnings = FALSE)
write.csv(cmp$folds, "analysis/outputs/positive_control_folds.csv", row.names = FALSE)
