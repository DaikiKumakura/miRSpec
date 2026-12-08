from fractions import Fraction
from math import comb, isclose, sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from mirspec import (
    calibrate_panel, estimate_effects, estimate_specificity, evaluate_panel,
    evaluate_ranking, fit_panel, score_panel,
)

n = 200
noise = [-sqrt((n - 1) / n), sqrt((n - 1) / n)] * (n // 2)
shift = [value - 2 for value in noise]
disease = [label for label in ("reference", "target", "other") for _ in range(n)]
expression = {
    "specific": noise + shift + noise,
    "shared": noise + shift + shift,
    "missing": noise + shift + [None] * n,
    "constant": [1] * len(disease),
}
effects = estimate_effects(expression, disease, "reference")
specificity = estimate_specificity(effects, "target", ["other"])
assert isclose(effects[0]["g"], -1.99622839, abs_tol=1e-7)
assert effects[1]["g"] == 0
assert [row["status"] for row in effects[5:]] == [
    "insufficient_samples", "zero_pooled_variance", "zero_pooled_variance"
]
assert isclose(specificity[0]["p_value"], 0.00134989803163, abs_tol=1e-12)
assert specificity[1]["p_value"] > 0.99
assert all(row["p_value"] is None for row in specificity[2:])
assert all(
    row["status"] == "incomplete"
    for row in estimate_specificity(effects, "target", ["other", "unmeasured"])
)

groups = ["reference", "reference", "target", "target", "other", "other"]
profile = evaluate_panel([0, 0, 0.5, 1, 0.5, 0], groups, "target", 0.5)
assert [row["rate"] for row in profile["by_disease"]] == [0, 1, 0.5]
assert profile["worst_fpr"] == 0.5
assert isclose(profile["by_disease"][0]["upper"], 0.657619772493347, abs_tol=1e-12)
try:
    evaluate_panel([0, float("inf")], ["target", "other"], "target", 0.5)
except ValueError:
    pass
else:
    raise AssertionError("non-finite scores must be rejected")
print("Python smoke checks passed")

scores = list(range(1, 101))
calibration = calibrate_panel(scores, ["other"] * 100, ["other"])
assert calibration["threshold"] == 99
assert calibration["comparison"] == ">"
assert calibration["by_disease"][0]["rank_descending"] == 2
panel = evaluate_panel([99, 100, 98], ["target", "other", "other"], "target",
                       calibration["threshold"], comparison=calibration["comparison"],
                       negative_groups=["other"])
assert panel["by_disease"][0]["positives"] == 0
assert panel["worst_fpr"] == 0.5

assert calibrate_panel([1] * 59, ["other"] * 59, ["other"])["threshold"] == 1
assert calibrate_panel([1] * 58, ["other"] * 58, ["other"])["threshold"] is None
short = calibrate_panel([1] * 72, ["other"] * 72, ["other", "missing"])
assert short["threshold"] is None
assert [row["status"] for row in short["by_disease"]] == ["ok", "missing_group"]
two_groups = calibrate_panel([2] * 72 + [1] * 72, ["b"] * 72 + ["a"] * 72, ["a", "b"])
assert two_groups["threshold"] == 2
assert [row["rank_descending"] for row in two_groups["by_disease"]] == [1, 1]

# Independent exact-arithmetic binomial oracle for several distinct rank regimes.
for count in (1, 10, 29, 58, 59, 100, 128):
    for alpha in (Fraction(1, 20), Fraction(1, 7), Fraction(2, 5)):
        for confidence in (Fraction(9, 10), Fraction(19, 20), Fraction(99, 100)):
            cdf = Fraction(0)
            expected_rank = None
            for k in range(count):
                cdf += comb(count, k) * alpha**k * (1 - alpha)**(count - k)
                if cdf > 1 - confidence:
                    break
                expected_rank = k + 1
            result = calibrate_panel(range(count), ["other"] * count, ["other"],
                                     float(alpha), float(confidence))
            assert result["by_disease"][0]["rank_descending"] == expected_rank
            assert result["threshold"] == (count - expected_rank if expected_rank else None)

empty = calibrate_panel([], [], ["other"])
assert empty["by_disease"][0]["status"] == "missing_group"
try:
    calibrate_panel([0.5], ["target"], ["other"])
except ValueError:
    pass
else:
    raise AssertionError("unexpected or positive labels must be rejected")
try:
    evaluate_panel([0, 1], ["target", "other"], "target", 0.5,
                   negative_groups=["other", "missing"])
except ValueError:
    pass
else:
    raise AssertionError("missing evaluation groups must be rejected")
print("Python calibration checks passed")

train_labels = ["target", "target", "benign", "benign", "borderline", "borderline"]
train = dict(shared=[5, 7, -1, 1, 5, 7], consistent=[-3, -1, -1, 1, -1, 1])
baseline = fit_panel(train, train_labels, "target", ["benign", "borderline"], 1, "pooled")
model = fit_panel(train, train_labels, "target", ["benign", "borderline"], 1)
assert baseline["features"][0]["feature"] == "shared"
assert model["features"][0]["feature"] == "consistent"
assert all(isclose(actual, expected, abs_tol=1e-12)
           for actual, expected in zip(score_panel(model, {"consistent": [0, -1]}), [0, 1]))
ranking = evaluate_ranking([1, 2, 0, 1, 1, 2], train_labels, "target", ["benign", "borderline"])
assert [row["auc"] for row in ranking] == [0.875, 0.5]
print("Python panel and ranking checks passed")
