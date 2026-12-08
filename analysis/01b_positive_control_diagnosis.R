# Diagnose the positive-control shortfall: same folds, compare panel variants
# with L1 logistic regression (glmnet). Distinguishes data/split problems from
# limitations of the univariate additive panel.
pkgload::load_all(quiet = TRUE)
source("analysis/R/read_geo.R")
geo <- read_series_matrix("data/raw/GSE106817_series_matrix.txt.gz")
desc <- geo$field("!Sample_description")
keep <- desc[[1L]] %in% c("Ovarian Cancer", "non-Cancer")
x <- geo$expression[keep, ]
group <- ifelse(desc[[1L]][keep] == "Ovarian Cancer", "ovarian_cancer", "non_cancer")
chip <- sub("_Cell[0-9]+$", "", desc[[2L]][keep])
set.seed(20261209)
folds <- miRSpec:::.assign_folds(group, chip, 5)
auc <- function(s, y) miRSpec:::.auc_delong(s[y == "ovarian_cancer"], s[y != "ovarian_cancer"], 0.95)[["auc"]]
res <- lapply(1:5, function(k) {
    tr <- folds != k; te <- !tr
    v <- c(
        panel_offset = auc(score_panel(fit_panel(x[tr, ], group[tr], "ovarian_cancer", method = "pooled"), x[te, ]), group[te]),
        panel_plain = auc(score_panel(fit_panel(x[tr, ], group[tr], "ovarian_cancer", method = "pooled", variance_offset = 0, max_correlation = 1), x[te, ]), group[te]),
        panel_30 = auc(score_panel(fit_panel(x[tr, ], group[tr], "ovarian_cancer", method = "pooled", max_features = 30), x[te, ]), group[te])
    )
    fit <- glmnet::cv.glmnet(x[tr, ], as.integer(group[tr] == "ovarian_cancer"), family = "binomial", nfolds = 5)
    nz <- sum(stats::coef(fit, s = "lambda.1se")[-1] != 0)
    c(v, lasso = auc(as.numeric(predict(fit, x[te, ], s = "lambda.1se")), group[te]), lasso_nonzero = nz)
})
print(round(colMeans(do.call(rbind, res)), 4))
