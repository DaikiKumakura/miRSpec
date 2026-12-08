"""Run an exploratory, array-blocked analysis of the public GSE106817 matrix."""

import argparse
from collections import Counter
import csv
import gzip
from hashlib import file_digest, sha256
from math import isfinite
from pathlib import Path
import re
from statistics import mean

from run_panel import evaluate_ranking, fit_panel, score_panel

LABELS = {"Ovarian Cancer": "target", "Benign Ovarian Disease": "benign",
          "Borderline Ovarian Tumor": "borderline"}
NEGATIVES = ["benign", "borderline"]
FOLDS = 5


def read_gse106817(path):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        metadata = {}
        for row in reader:
            if not row:
                continue
            key, *values = row
            if key == "!series_matrix_table_begin":
                break
            if key in ("!Series_geo_accession", "!Sample_geo_accession", "!Sample_description"):
                metadata.setdefault(key, []).append(values)
        if metadata["!Series_geo_accession"] != [["GSE106817"]]:
            raise ValueError("expected the GSE106817 Series Matrix")
        ids, = metadata["!Sample_geo_accession"]
        diagnosis, arrays = metadata["!Sample_description"]
        if len(ids) != len(diagnosis) or len(ids) != len(arrays) or len(set(ids)) != len(ids):
            raise ValueError("sample annotations must align with unique GEO accessions")
        if next(reader) != ["ID_REF", *ids]:
            raise ValueError("matrix header does not match the sample annotations")
        keep = [i for i, label in enumerate(diagnosis) if label in LABELS]
        disease = [LABELS[diagnosis[i]] for i in keep]
        selected_arrays = [arrays[i] for i in keep]
        if (not all(re.fullmatch(r"[A-Za-z0-9]+_Cell\d+", item) for item in selected_arrays)
                or len(set(selected_arrays)) != len(selected_arrays)):
            raise ValueError("expected unique array cell annotations")
        chips = [item.rsplit("_Cell", 1)[0] for item in selected_arrays]
        expression = {}
        for row in reader:
            if row == ["!series_matrix_table_end"]:
                break
            if len(row) != len(ids) + 1 or row[0] in expression:
                raise ValueError("unexpected assay row width or duplicate feature")
            values = [float(row[i + 1]) for i in keep]
            if not all(map(isfinite, values)):
                raise ValueError(f"non-finite expression in {row[0]}")
            expression[row[0]] = values
        else:
            raise ValueError("matrix ended before its end marker")
    return Counter(diagnosis), disease, chips, expression


def article_tables(disease, chips, expression):
    assignments = [int.from_bytes(sha256(chip.encode()).digest(), "big") % FOLDS for chip in chips]
    out = {key: [] for key in ("fold_counts", "fold_auc", "features", "summary")}
    for fold in range(FOLDS):
        train = [i for i, assigned in enumerate(assignments) if assigned != fold]
        test = [i for i, assigned in enumerate(assignments) if assigned == fold]
        labels_train = [disease[i] for i in train]
        labels_test = [disease[i] for i in test]
        for label in ["target", *NEGATIVES]:
            out["fold_counts"].append(dict(fold=fold + 1, disease=label,
                                           n_train=labels_train.count(label),
                                           n_test=labels_test.count(label)))
        training = {feature: [values[i] for i in train] for feature, values in expression.items()}
        for method in ("pooled", "worst_group"):
            model = fit_panel(training, labels_train, "target", NEGATIVES, 10, method)
            if len(model["features"]) != 10:
                raise ValueError("both exploratory panels must have ten features in every fold")
            held_out = {row["feature"]: [expression[row["feature"]][i] for i in test]
                        for row in model["features"]}
            scores = score_panel(model, held_out)
            metrics = evaluate_ranking(scores, labels_test, "target", NEGATIVES)
            out["features"].extend(dict(method=method, fold=fold + 1, **row)
                                   for row in model["features"])
            out["fold_auc"].extend(dict(method=method, fold=fold + 1, **row) for row in metrics)
    for method in ("pooled", "worst_group"):
        rows = [row for row in out["fold_auc"] if row["method"] == method]
        worst = [min(row["auc"] for row in rows if row["fold"] == fold)
                 for fold in range(1, FOLDS + 1)]
        out["summary"].append(dict(method=method, mean_worst_auc=mean(worst),
                                   min_worst_auc=min(worst), max_worst_auc=max(worst),
                                   mean_benign_auc=mean(row["auc"] for row in rows
                                                        if row["disease"] == "benign"),
                                   mean_borderline_auc=mean(row["auc"] for row in rows
                                                            if row["disease"] == "borderline")))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    counts, disease, chips, expression = read_gse106817(args.matrix)
    output = article_tables(disease, chips, expression)
    output["geo_counts"] = [dict(diagnosis=label, n=count) for label, count in counts.items()]
    with args.matrix.open("rb") as handle:
        digest = file_digest(handle, "sha256").hexdigest()
    output["provenance"] = [dict(series="GSE106817", sha256=digest, n_features=len(expression),
                                 n_assayed=len(disease), n_array_ids=len(set(chips)),
                                 n_folds=FOLDS, panel_size=10)]
    args.output.mkdir()
    for name, rows in output.items():
        with (args.output / f"{name}.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
