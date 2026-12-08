# Auditing three published serum miRNA panels (2026-12-09)

Usefulness check pre-agreed for the release: can a user audit a published
panel against every comparator group in about ten lines? Script:
`03_published_panels.R` (the user-facing function `audit_published()` is 9
lines). Data: GEO Series Matrices (hashes in [`GEO.md`](GEO.md); GSE113486
added for this check).

**Method.** The published marker sets are used. Their coefficients are not
all public, so each marker set is refitted with logistic regression on a 50%
stratified split. The threshold is calibrated on 25% (FPR ≤ 0.10 per group,
90% confidence), and the panel is audited on the remaining 25% (seed
20261209, one split). The published models are not reproduced exactly; the
question asked is only whether the *marker sets* are specific.

| Panel (paper, data) | Comparator the paper emphasized: test AUROC | Weakest comparators (test AUROC, 95% CI) |
| --- | --- | --- |
| Ovarian cancer, 10 miRNAs (Yokoi 2018, GSE106817) | non-cancer 0.995 | esophageal cancer 0.49 [0.35, 0.63]; benign ovarian 0.59 [0.37, 0.78] (n = 8); borderline 0.62 [0.46, 0.76]; lung 0.66 |
| Prostate cancer, 2 miRNAs (Urabe 2019, GSE112264) | negative biopsy 0.981 | sarcoma 0.49, biliary tract 0.50, bladder 0.54, pancreatic 0.55 (CIs include 0.5) |
| Bladder cancer, 7 miRNAs (Usuba 2019, GSE113486) | non-cancer 0.995 | biliary tract 0.83 [0.65, 0.93]; gastric 0.89 [0.64, 0.97]; all others ≥ 0.96 |

In every dataset at least one comparator group had fewer test samples than
needed to certify a per-group FPR limit. In all three, `calibrate_threshold()`
refused to give a threshold and named the groups that were too small
(n = 8–30 per other-cancer group in the test split; 45–47 needed). The audit
therefore reported rank-based metrics only, as designed.

**Reading.** The prostate and ovarian marker sets separate their target from
the controls they were built against, but not from several other cancers. The
bladder set is close to cancer-specific. This is not a criticism of the
original studies: the papers built separate models for other comparisons, and
a screening test need not be cancer-type specific. It shows the per-group
view the package is built for: a pooled "other cancers" AUROC would average
these failures away.

**Limits.** One random split; small comparator groups (wide intervals);
refitted rather than published coefficients; single-institution biobank
data, where collection and storage differences can inflate the AUROC against
controls.
