"""Run a paired synthetic benchmark and export a tutorial dataset."""

import argparse
import csv
from pathlib import Path
from random import Random
from statistics import mean, median

from run_panel import analyze, METADATA

TARGET = "target"
NEGATIVES = ["benign", "borderline"]
FEATURES = ["shared_1", "shared_2", "consistent_1", "consistent_2", "noise_1", "noise_2"]
SCENARIOS = ("shared_with_borderline", "homogeneous_negatives", "borderline_test_shift")
COUNTS = {"train": (80, 320, 40), "calibration": (0, 240, 240), "test": (400, 400, 400)}


def simulate(seed, scenario):
    rng = Random(seed)
    shifts = {TARGET: (3.0, 3.0, 1.6, -1.6, 0.0, 0.0),
              "benign": (0.0,) * len(FEATURES), "borderline": (0.0,) * len(FEATURES)}
    if scenario != "homogeneous_negatives":
        shifts["borderline"] = (3.0, 3.0, 0.0, 0.0, 0.0, 0.0)
    rows = []
    for split, counts in COUNTS.items():
        for label, count in zip([TARGET, *NEGATIVES], counts):
            locations = shifts[label]
            if scenario == "borderline_test_shift" and split == "test" and label == "borderline":
                locations = (3.0, 3.0, 0.8, -0.8, 0.0, 0.0)
            for index in range(count):
                identifier = f"{split}-{label}-{index + 1:04d}"
                row = dict(sample_id=identifier, patient_id=identifier, split=split, disease=label)
                row.update({name: round(rng.gauss(location, 1.0), 7)
                            for name, location in zip(FEATURES, locations)})
                rows.append(row)
    return rows


def write_csv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, columns)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=40)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    args.output.mkdir()
    runs = []
    summary = []
    for scenario in SCENARIOS:
        deltas = {"sensitivity": [], "worst_auc": []}
        by_method = {key: [] for key in ("pooled", "worst_group")}
        for seed in range(1001, 1001 + args.repeats):
            rows = simulate(seed, scenario)
            if seed == 1001 and scenario == SCENARIOS[0]:
                write_csv(args.output / "demo.csv", METADATA + FEATURES, rows)
            result = analyze(rows, FEATURES, TARGET, NEGATIVES, 2)
            for metrics in result["summary"]:
                method = metrics["method"]
                selected = [r["feature"] for r in result["features"] if r["method"] == method]
                by_method[method].append(metrics)
                runs.append(dict(scenario=scenario, seed=seed, selected="|".join(selected), **metrics))
            baseline, comparison = result["summary"]
            for key in deltas:
                deltas[key].append(comparison[key] - baseline[key])
        for method, performance in by_method.items():
            summary.append(dict(scenario=scenario, method=method, repeats=args.repeats,
                                mean_sensitivity=mean(r["sensitivity"] for r in performance),
                                mean_worst_auc=mean(r["worst_auc"] for r in performance),
                                median_worst_fpr=median(r["worst_fpr"] for r in performance),
                                observed_fpr_above_05=sum(r["worst_fpr"] > 0.05 for r in performance),
                                mean_paired_sensitivity_delta=mean(deltas["sensitivity"]),
                                min_paired_sensitivity_delta=min(deltas["sensitivity"]),
                                max_paired_sensitivity_delta=max(deltas["sensitivity"]),
                                mean_paired_worst_auc_delta=mean(deltas["worst_auc"])))
    write_csv(args.output / "runs.csv", list(runs[0]), runs)
    write_csv(args.output / "summary.csv", list(summary[0]), summary)


if __name__ == "__main__":
    main()
