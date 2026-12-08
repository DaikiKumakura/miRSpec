# GSE112264 benchmark results (2026-12-09)

Protocol: [`PROTOCOL_GSE112264.md`](PROTOCOL_GSE112264.md), committed before the
data were downloaded. Script: `02_gse112264_benchmark.R`. Inputs and hashes:
[`GEO.md`](GEO.md).

## Data

Prostate cancer 809, negative prostate biopsy 241, and ten other cancers with
50 samples each (biliary tract, bladder, colorectal, esophageal, gastric,
glioma, hepatocellular, lung, pancreatic, sarcoma); all samples male.
The 41 non-cancer volunteers were excluded as pre-specified. No array pair
exceeded r = 0.995, so no duplicates were removed.

## Primary analysis (as pre-specified): not estimable

With eleven comparator groups, `calibrate_threshold(max_fpr = 0.10,
confidence = 0.90)` needs at least 45 calibration samples per group. The
25% calibration split leaves about 12 per other-cancer group, so a threshold
could not be calibrated in any of the 20 repetitions, for any method. The
pre-specified sensitivity comparison is therefore not estimable. This is a
protocol design error (group sizes were not known when it was written), and
it illustrates the problem `plan_sample_size()` is meant to catch before data
collection.

Per-group test AUROC (secondary endpoint, mean of 20 repetitions):

| Comparator | Pooled panel | Worst-group panel | L1 logistic | Reweighted L1 |
| --- | ---: | ---: | ---: | ---: |
| Negative biopsy | 0.934 | 0.861 | 0.999 | 0.994 |
| **Bladder cancer** | **0.822** | **0.839** | **0.892** | **0.897** |
| Biliary tract | 0.949 | 0.932 | 0.995 | 0.993 |
| Colorectal | 0.977 | 0.926 | 1.000 | 0.999 |
| Esophageal | 0.995 | 0.978 | 1.000 | 1.000 |
| Gastric | 0.941 | 0.921 | 0.997 | 0.996 |
| Glioma | 0.912 | 0.962 | 0.995 | 0.993 |
| Hepatocellular | 0.970 | 0.932 | 0.998 | 0.997 |
| Lung | 0.962 | 0.948 | 0.996 | 0.995 |
| Pancreatic | 0.983 | 0.952 | 0.998 | 0.997 |
| Sarcoma | 0.994 | 0.961 | 1.000 | 1.000 |
| Minimum per repetition (mean) | 0.820 | 0.824 | 0.892 | 0.897 |

Bladder cancer is the weakest comparator for every method: a pooled
"other cancers" specificity would hide that a prostate cancer serum score
separates bladder cancer much less well than any other comparator.

## Deviation D1 (decided after seeing the group sizes)

The ten other-cancer groups were pooled into one `other_cancer` comparator
(negative biopsy kept separate), for fitting, calibration and testing.

| Method | Sensitivity | Worst comparator FPR | Repetitions with any FPR > 0.10 | Minimum AUROC |
| --- | ---: | ---: | ---: | ---: |
| Pooled panel | 0.722 | 0.067 | 3/20 | 0.938 |
| Worst-group panel | 0.561 | 0.052 | 2/20 | 0.914 |
| L1 logistic | 0.943 | 0.063 | 2/20 | 0.985 |
| Reweighted L1 logistic | 0.941 | 0.059 | 1/20 | 0.985 |

Pre-specified decision rule applied to D1:

- Worst-group vs pooled panel: mean paired sensitivity difference −0.161
  (2.5th–97.5th percentile −0.528 to 0.026): **no demonstrated difference**;
  the point estimate favors pooled selection.
- Reweighted vs plain L1: −0.002 (−0.022 to 0.015): **no demonstrated
  difference**.

Calibrated thresholds kept every comparator's test FPR at or below 0.10 in
17–19 of 20 repetitions per method, consistent with the 90% confidence target
given test-set sampling noise.

## Interpretation and limitations

- Comparator-aware *selection* did not improve sensitivity on this cohort;
  the multivariable L1 model dominated both univariate panels. The package's
  claim therefore rests on the *audit* and *calibration* functions, not on
  `worst_group` selection, which remains an option to compare, not a default
  recommendation.
- AUROC 0.999 for prostate cancer vs negative biopsy is implausibly high for
  a clinical setting in which PSA performs poorly. Collection, storage or
  timing differences between the groups may contribute; patient-level and
  storage metadata are not public, so this cannot be checked here.
- Other-cancer groups of 50 are too small to certify a per-group FPR limit;
  per-group AUROC estimates have wide intervals.
- All samples come from one biobank and one platform; no external validation.
