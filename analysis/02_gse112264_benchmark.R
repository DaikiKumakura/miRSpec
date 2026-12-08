# GSE112264 benchmark following analysis/PROTOCOL_GSE112264.md.
# Rscript analysis/02_gse112264_benchmark.R
pkgload::load_all(quiet = TRUE)
source("analysis/R/read_geo.R")
out <- "analysis/outputs/gse112264"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

geo <- read_series_matrix("data/raw/GSE112264_series_matrix.txt.gz")
chars <- geo$field("!Sample_characteristics_ch1")
state <- sub("^disease state: ", "", chars[[which(vapply(chars, function(v)
    all(startsWith(v, "disease state: ")), logical(1L)))]])
label <- c("Prostate Cancer" = "prostate_cancer",
           "Negative prostate biopsy" = "negative_biopsy")[state]
others <- setdiff(unique(state), c(names(label[!is.na(label)]), "non-Cancer"))
label[state %in% others] <- gsub("[^a-z]+", "_", tolower(state[state %in% others]))
label[state == "non-Cancer"] <- NA # other-hospital volunteers: excluded (protocol)
counts <- as.data.frame(table(state, useNA = "ifany"))
write.csv(counts, file.path(out, "group_counts.csv"), row.names = FALSE)

x_all <- geo$expression
keep <- !is.na(label)
x <- x_all[keep, ]
group <- unname(label[keep])
ids <- geo$ids[keep]

# Pre-check: near-duplicate arrays (r > 0.995), drop the later GSM.
r <- stats::cor(t(x))
r[lower.tri(r, diag = TRUE)] <- NA
pairs <- which(r > 0.995, arr.ind = TRUE)
dups <- data.frame(first = ids[pairs[, 1]], second = ids[pairs[, 2]], r = r[pairs])
write.csv(dups, file.path(out, "duplicate_pairs.csv"), row.names = FALSE)
drop <- unique(pairs[, 2])
if (length(drop)) { x <- x[-drop, ]; group <- group[-drop]; ids <- ids[-drop] }
cat("Duplicate pairs:", nrow(dups), " removed:", length(drop), "\n")
print(table(group))

target <- "prostate_cancer"
lasso_scores <- function(xtr, gtr, xev, reweight) {
    y <- as.integer(gtr == target)
    w <- rep(1, length(y))
    if (reweight) {
        comp <- gtr[y == 0]
        per <- table(comp)
        w[y == 0] <- (sum(y == 0) / length(per)) / as.numeric(per[comp])
        w[y == 1] <- sum(w[y == 0]) / sum(y == 1)
        w <- w / mean(w)
    }
    fit <- glmnet::cv.glmnet(xtr, y, family = "binomial", weights = w, nfolds = 5)
    lapply(xev, function(m) as.numeric(stats::predict(fit, m, s = "lambda.1se")))
}

run_design <- function(design, grp) {
    comps <- setdiff(unique(grp), target)
    res <- list(); aucs <- list()
    for (rep in 1:20) {
        set.seed(20261209 + rep)
        part <- character(length(grp))
        for (g in unique(grp)) {
            i <- which(grp == g); i <- i[sample.int(length(i))]
            n <- length(i); a <- floor(n * 0.5); b <- floor(n * 0.75)
            part[i[seq_len(a)]] <- "train"
            part[i[(a + 1):b]] <- "calibration"
            part[i[(b + 1):n]] <- "test"
        }
        tr <- part == "train"; ca <- part == "calibration"; te <- part == "test"
        sets <- list(ca = x[ca, ], te = x[te, ])
        scores <- list()
        for (m in c("pooled", "worst_group")) {
            p <- fit_panel(x[tr, ], grp[tr], target, method = m, max_features = 10)
            scores[[m]] <- lapply(sets, function(s) score_panel(p, s))
        }
        scores$lasso <- lasso_scores(x[tr, ], grp[tr], sets, FALSE)
        scores$lasso_reweighted <- lasso_scores(x[tr, ], grp[tr], sets, TRUE)
        for (m in names(scores)) {
            neg <- grp[ca] != target
            cal <- calibrate_threshold(scores[[m]]$ca[neg], grp[ca][neg], comps,
                                       max_fpr = 0.10, confidence = 0.90)
            feasible <- !is.na(cal$threshold)
            au <- audit_specificity(scores[[m]]$te, grp[te], target,
                                    threshold = if (feasible) cal else NULL,
                                    max_fpr = 0.10, confidence = 0.90)
            tab <- au$table
            comp_tab <- tab[tab$role == "comparator", ]
            res[[length(res) + 1]] <- data.frame(
                design = design, repetition = rep, method = m, feasible = feasible,
                n_required = cal$by_group$n_required[1], min_calibration_n = min(cal$by_group$n),
                sensitivity = if (feasible) tab$rate[tab$role == "target"] else NA,
                worst_fpr = if (feasible) max(comp_tab$rate) else NA,
                any_fpr_above = if (feasible) any(comp_tab$rate > 0.10) else NA,
                min_auc = min(comp_tab$auc))
            aucs[[length(aucs) + 1]] <- data.frame(design = design, repetition = rep,
                                                   method = m, group = comp_tab$group,
                                                   n_test = comp_tab$n, auc = comp_tab$auc,
                                                   fpr = comp_tab$rate)
        }
        cat(design, "repetition", rep, "done\n")
    }
    list(summary = do.call(rbind, res), groups = do.call(rbind, aucs))
}

# Primary design (protocol): every disease group is its own comparator.
primary <- run_design("protocol_11_comparators", group)
# Deviation D1 (decided after seeing group sizes): the ten other-cancer groups
# (50 each) are too small to calibrate individually, so they are pooled into
# one 'other_cancer' comparator; negative biopsy stays separate.
grp_d1 <- ifelse(group %in% c(target, "negative_biopsy"), group, "other_cancer")
d1 <- run_design("deviation_D1_2_comparators", grp_d1)

summary <- rbind(primary$summary, d1$summary)
groups <- rbind(primary$groups, d1$groups)
write.csv(summary, file.path(out, "repetitions.csv"), row.names = FALSE)
write.csv(groups, file.path(out, "group_metrics.csv"), row.names = FALSE)

decide <- function(s, a, b) {
    sa <- s[s$method == a, ]; sb <- s[s$method == b, ]
    d <- sa$sensitivity[order(sa$repetition)] - sb$sensitivity[order(sb$repetition)]
    if (all(is.na(d))) return(data.frame(comparison = paste(a, "-", b), n = 0,
                                         mean_diff = NA, p2.5 = NA, p97.5 = NA,
                                         verdict = "not estimable (calibration infeasible)"))
    d <- d[!is.na(d)]
    q <- stats::quantile(d, c(0.025, 0.975), names = FALSE)
    data.frame(comparison = paste(a, "-", b), n = length(d), mean_diff = mean(d),
               p2.5 = q[1], p97.5 = q[2],
               verdict = if (mean(d) > 0 && q[1] > 0) paste(a, "better") else
                   "no demonstrated difference")
}
verdicts <- do.call(rbind, lapply(split(summary, summary$design), function(s) cbind(
    design = s$design[1], rbind(decide(s, "worst_group", "pooled"),
                                decide(s, "lasso_reweighted", "lasso")))))
write.csv(verdicts, file.path(out, "verdicts.csv"), row.names = FALSE)
agg <- aggregate(cbind(feasible, sensitivity, worst_fpr, any_fpr_above, min_auc) ~ design + method,
                 data = transform(summary, feasible = as.numeric(feasible),
                                  any_fpr_above = as.numeric(any_fpr_above)),
                 FUN = mean, na.action = na.pass)
write.csv(agg, file.path(out, "method_summary.csv"), row.names = FALSE)
print(agg, digits = 3)
print(verdicts, digits = 3)
