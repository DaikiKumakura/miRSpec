"""Compare two feature-ranking rules on a presplit expression CSV."""

import argparse
import csv
from math import isfinite
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from mirspec import calibrate_panel, evaluate_panel, evaluate_ranking, fit_panel, score_panel

METADATA = ["sample_id", "patient_id", "split", "disease"]
OUTPUT_FIELDS = {
    "features": ["feature", "center", "scale", "weight", "rank_value"],
    "calibration": ["disease", "n", "rank_descending", "threshold", "status"],
    "ranking": ["disease", "n_target", "n_negative", "auc"],
    "metrics": ["disease", "metric", "n", "positives", "rate", "lower", "upper"],
    "summary": ["n_features", "worst_auc", "threshold", "comparison", "sensitivity", "worst_fpr"],
}


def read_cohort(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames or []
        if (len(set(columns)) != len(columns) or not set(METADATA) < set(columns) or
                any(not column.strip() for column in columns)):
            raise ValueError("CSV requires unique named columns, the four metadata fields and features")
        features = [column for column in columns if column not in METADATA]
        rows = list(reader)
    if any(None in row or any(value is None for value in row.values()) for row in rows):
        raise ValueError("every data row must match the CSV header")
    for row in rows:
        for feature in features:
            value = float(row[feature])
            if not isfinite(value):
                raise ValueError(f"{feature} must be finite for sample {row['sample_id']}")
            row[feature] = value
    return rows, features


def analyze(rows, features, target, negative_groups, size):
    expected_splits = ("train", "calibration", "test")
    splits = {split: [] for split in expected_splits}
    for key in ("sample_id", "patient_id"):
        values = [row[key] for row in rows]
        if any(not value.strip() for value in values) or len(set(values)) != len(values):
            raise ValueError(f"{key} must be non-blank and unique across all splits")
    for row in rows:
        if row["split"] not in splits:
            raise ValueError("split must be train, calibration or test")
        splits[row["split"]].append(row)
    labels = {split: [row["disease"] for row in group] for split, group in splits.items()}
    if set(labels["calibration"]) - {target, *negative_groups}:
        raise ValueError("calibration contains an unexpected disease")
    negatives = [row for row in splits["calibration"] if row["disease"] != target]

    def expression(group):
        return {feature: [row[feature] for row in group] for feature in features}

    train, test, calibration = map(expression, (splits["train"], splits["test"], negatives))
    output = {name: [] for name in OUTPUT_FIELDS}
    for method in ("pooled", "worst_group"):
        model = fit_panel(train, labels["train"], target, negative_groups, size, method)
        scores = score_panel(model, test)
        calibrated = calibrate_panel(score_panel(model, calibration),
                                     [row["disease"] for row in negatives], negative_groups)
        ranking = evaluate_ranking(scores, labels["test"], target, negative_groups)
        threshold = calibrated["threshold"]
        metrics = []
        worst_fpr = sensitivity = None
        if threshold is not None:
            result = evaluate_panel(scores, labels["test"], target, threshold,
                                    calibrated["comparison"], negative_groups)
            metrics = result["by_disease"]
            worst_fpr = result["worst_fpr"]
            sensitivity = next(row["rate"] for row in metrics if row["metric"] == "sensitivity")
        summary = dict(n_features=len(model["features"]), worst_auc=min(row["auc"] for row in ranking),
                       threshold=threshold, comparison=calibrated["comparison"],
                       sensitivity=sensitivity, worst_fpr=worst_fpr)
        tables = dict(features=model["features"], calibration=calibrated["by_disease"],
                      ranking=ranking, metrics=metrics, summary=[summary])
        for name, table in tables.items():
            output[name].extend(dict(method=method, **row) for row in table)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("size", type=int)
    parser.add_argument("target")
    parser.add_argument("negative_groups", nargs="+")
    args = parser.parse_args()
    try:
        rows, features = read_cohort(args.input)
        output = analyze(rows, features, args.target, args.negative_groups, args.size)
    except (OSError, ValueError) as error:
        parser.exit(2, f"{error}\n")
    # Requiring a new output directory protects preceding research runs.
    args.output.mkdir()
    for name, rows in output.items():
        with (args.output / f"{name}.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, ["method", *OUTPUT_FIELDS[name]])
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
