# Analyses (not part of the R package)

Run from the repository root with the package source loaded via
`pkgload::load_all()`. Raw GEO files go to `data/raw/` (not tracked); see
[`GEO.md`](GEO.md) for download commands. Outputs are written to
`analysis/outputs/` (not tracked).

| Script | Purpose |
| --- | --- |
| `01_positive_control.R` | Pre-specified pipeline check on GSE106817: ovarian cancer vs non-cancer, array-blocked 5-fold CV x 2, pass if mean AUROC >= 0.97. |
| `01b_positive_control_diagnosis.R` | Same folds; panel variants vs L1 logistic regression. |
| `03_published_panels.R` | Usefulness check: per-group audit of three published panels ([results](RESULTS_published_panels.md)). |
| `PROTOCOL_GSE112264.md` | Benchmark protocol fixed before the GSE112264 data were opened. |
| `prototype/` | Earlier Python/R prototype, synthetic benchmark and first GEO analyses (kept for provenance). |

## Positive control record (2026-12-09)

- First run, with panel defaults `variance_offset = "median"` and
  `max_correlation = 0.9`: mean AUROC **0.967** (range 0.931–0.988) — **FAIL**.
- Diagnosis on identical folds: L1 logistic regression 0.999 (37 non-zero
  coefficients), plain panel (no offset, no pruning) 0.979, 30-feature panel
  with offset 0.970. Data, labels and splits are therefore sound; the shortfall
  came from the new panel defaults.
- Defaults were reverted to `variance_offset = 0`, `max_correlation = 1`
  (the prototype's behavior); the options remain available.
- Rerun with the reverted defaults: mean AUROC **0.980** (range 0.960–0.992) —
  **PASS**. The defaults were chosen on this positive-control dataset, not on
  the benchmark data.
- Implication: the univariate panel is weaker than L1 logistic regression, so
  the benchmark must include L1 baselines; the audit functions are
  model-agnostic and remain the package's core.
