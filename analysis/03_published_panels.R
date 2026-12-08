# Usefulness check: audit three published serum miRNA panels per comparator group.
# Published coefficients are not used (not all are public): each marker set is
# refitted by logistic regression on a 50% training split; threshold calibrated on
# 25% (FPR <= 0.10 per group, 90% confidence); audited on the remaining 25%.
pkgload::load_all(quiet = TRUE)
source("analysis/R/read_geo.R")
set.seed(20261209)
split3 <- function(g) { p <- character(length(g)); for (k in unique(g)) { i <- sample(which(g == k))
    n <- length(i); p[i] <- rep(c("train", "cal", "test"), c(floor(n / 2), floor(n / 4), n - floor(n / 2) - floor(n / 4))) }; p }

audit_published <- function(x, group, target, markers) {   # the user-facing part
    part <- split3(group); d <- data.frame(y = group == target, x[, markers])
    fit <- glm(y ~ ., binomial, d[part == "train", ])
    s <- predict(fit, d)
    neg <- part == "cal" & group != target
    thr <- calibrate_threshold(s[neg], group[neg], max_fpr = 0.10, confidence = 0.90)
    audit_specificity(s[part == "test"], group[part == "test"], target,
                      threshold = if (is.na(thr$threshold)) NULL else thr, max_fpr = 0.10, confidence = 0.90)
}

label <- function(v) gsub("[^a-z]+", "_", tolower(v))
out <- list()
# 1. Ovarian cancer, Yokoi et al. 2018 (GSE106817), 10 miRNAs
g1 <- read_series_matrix("data/raw/GSE106817_series_matrix.txt.gz")
d1 <- g1$field("!Sample_description")[[1]]; k1 <- d1 != "OV_others"
out$ovarian <- audit_published(g1$expression[k1, ], label(d1[k1]), "ovarian_cancer",
    c("MIMAT0000510","MIMAT0004952","MIMAT0015064","MIMAT0025846","MIMAT0018981",
      "MIMAT0023701","MIMAT0015079","MIMAT0005929","MIMAT0015065","MIMAT0019699"))
# 2. Prostate cancer, Urabe et al. 2019 (GSE112264), 2 miRNAs
g2 <- read_series_matrix("data/raw/GSE112264_series_matrix.txt.gz")
c2 <- g2$field("!Sample_characteristics_ch1"); s2 <- sub("^disease state: ", "", c2[[1]])
out$prostate <- audit_published(g2$expression, label(s2), "prostate_cancer",
    c("MIMAT0000071","MIMAT0022713"))
# 3. Bladder cancer, Usuba et al. 2019 (GSE113486), 7 miRNAs
g3 <- read_series_matrix("data/raw/GSE113486_series_matrix.txt.gz")
c3 <- g3$field("!Sample_characteristics_ch1")
s3 <- sub("^disease status: ", "", c3[[which(sapply(c3, function(v) startsWith(v[1], "disease status")))]])
out$bladder <- audit_published(g3$expression, label(s3), "bladder_cancer",
    c("MIMAT0023712","MIMAT0025856","MIMAT0019337","MIMAT0027038","MIMAT0022838",
      "MIMAT0027562","MIMAT0019788"))
dir.create("analysis/outputs", showWarnings = FALSE)
for (n in names(out)) { cat("\n=====", n, "\n"); print(out[[n]])
    write.csv(as.data.frame(out[[n]]), sprintf("analysis/outputs/published_%s.csv", n), row.names = FALSE) }
