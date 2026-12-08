"""Single-cohort disease specificity for normalized expression and external scores."""

from collections.abc import Mapping
from bisect import bisect_left, bisect_right
from math import erfc, exp, isfinite, lgamma, log, log1p, sqrt
from numbers import Integral, Real
from operator import ge, gt
from statistics import mean, variance


def _labels(values, name):
    if isinstance(values, str):
        raise ValueError(f"{name} must be a sequence of labels")
    values = list(values)
    if not values or any(not isinstance(v, str) or not v.strip() for v in values):
        raise ValueError(f"{name} must contain non-blank strings")
    return values


def _finite(value):
    return isinstance(value, Real) and not isinstance(value, bool) and isfinite(value)


def _groups(disease):
    groups = {}
    for index, label in enumerate(_labels(disease, "disease")):
        groups.setdefault(label, []).append(index)
    return groups


def _normal_tail(z):
    return erfc(z / sqrt(2)) / 2


def estimate_effects(expression, disease, reference):
    """Return one Hedges g contrast per feature and non-reference disease."""
    groups = _groups(disease)
    if reference not in groups or len(groups) < 2:
        raise ValueError("supply an observed reference and at least one other group")
    if not isinstance(expression, Mapping) or not expression:
        raise ValueError("expression must map feature names to sample vectors")
    _labels(expression, "feature names")
    sample_count = sum(map(len, groups.values()))
    rows = []
    for feature, values in expression.items():
        values = list(values)
        if len(values) != sample_count or any(
            v is not None and not _finite(v) and not (isinstance(v, Real) and v != v)
            for v in values
        ):
            raise ValueError(f"{feature} must contain one numeric or missing value per sample")
        summaries = {}
        for label, indices in groups.items():
            observed = [float(values[i]) for i in indices if _finite(values[i])]
            n = len(observed)
            summaries[label] = (n, mean(observed), variance(observed)) if n >= 2 else (n, None, None)
        n_ref, mean_ref, var_ref = summaries[reference]
        for label, (n, avg, var) in summaries.items():
            if label == reference:
                continue
            row = dict(feature=feature, disease=label, reference=reference, n_group=n,
                       n_reference=n_ref, g=None, se=None, status="insufficient_samples")
            if min(n, n_ref) >= 2:
                df = n + n_ref - 2
                pooled = ((n - 1) * var + (n_ref - 1) * var_ref) / df
                row["status"] = "zero_pooled_variance"
                if pooled > 0:
                    correction = exp(lgamma(df / 2) - lgamma((df - 1) / 2) - log(df / 2) / 2)
                    g = correction * (avg - mean_ref) / sqrt(pooled)
                    row.update(g=g, se=sqrt(1 / n + 1 / n_ref + g * g / (2 * (n + n_ref))),
                               status="ok")
            rows.append(row)
    return rows


def estimate_specificity(effects, target, comparators, delta_target=0.8, delta_other=0.3):
    """Return per-feature p-values for target magnitude and comparator equivalence."""
    comparators = _labels(comparators, "comparators")
    if target in comparators or len(set(comparators)) != len(comparators):
        raise ValueError("comparators must be distinct non-target groups")
    if not (_finite(delta_target) and _finite(delta_other) and 0 < delta_other < delta_target):
        raise ValueError("require 0 < delta_other < delta_target")
    contrasts = {}
    references = set()
    for row in effects:
        by_disease = contrasts.setdefault(row["feature"], {})
        label = row["disease"]
        if label in by_disease:
            raise ValueError("duplicate feature/disease contrast")
        by_disease[label] = (row["g"], row["se"])
        references.add(row["reference"])
    if len(references) != 1 or references & set([target, *comparators]):
        raise ValueError("effects must use one common reference outside the evaluated groups")
    results = []
    for feature, by_disease in contrasts.items():
        required = [by_disease.get(label, (None, None)) for label in [target, *comparators]]
        row = dict(feature=feature, target=target, p_target=None, p_comparators=None,
                   p_value=None, status="incomplete")
        if all(_finite(g) and _finite(se) and se > 0 for g, se in required):
            g, se = required[0]
            p_target = min(1, 2 * _normal_tail((abs(g) - delta_target) / se))
            p_comparators = max(_normal_tail((delta_other - abs(g)) / se)
                                for g, se in required[1:])
            row.update(p_target=p_target, p_comparators=p_comparators,
                       p_value=max(p_target, p_comparators), status="ok")
        results.append(row)
    return results


def _validate_scores(scores, count):
    if len(scores) != count or not all(map(_finite, scores)):
        raise ValueError("supply one finite score per sample")


def fit_panel(expression, disease, target, negative_groups, max_features=3, method="worst_group"):
    """Fit a diagonal linear score with pooled or worst-group feature ranking."""
    groups = _groups(disease)
    negative_groups = _labels(negative_groups, "negative_groups")
    expected = set(negative_groups)
    if (target not in groups or len(expected) != len(negative_groups) or
            expected != set(groups) - {target} or min(map(len, groups.values())) < 2):
        raise ValueError("training requires the target and at least two samples per specified group")
    if method not in ("pooled", "worst_group"):
        raise ValueError("method must be pooled or worst_group")
    if not isinstance(max_features, Integral) or isinstance(max_features, bool) or max_features < 1:
        raise ValueError("max_features must be a positive integer")
    if not isinstance(expression, Mapping) or not expression:
        raise ValueError("expression must map feature names to sample vectors")
    _labels(expression, "feature names")
    n = sum(map(len, groups.values()))
    n_negative = n - len(groups[target])
    candidates = []
    for feature, vector in expression.items():
        values = list(vector)
        _validate_scores(values, n)
        by_group = {label: [float(values[i]) for i in indices] for label, indices in groups.items()}
        means = {label: mean(values) for label, values in by_group.items()}
        scale = sqrt(mean(variance(values) for values in by_group.values()))
        if scale == 0:
            continue
        center = sum(means[label] * len(groups[label]) / n_negative for label in negative_groups)
        weight = (means[target] - center) / scale
        differences = [(means[target] - means[label]) / scale for label in negative_groups]
        rank_value = abs(weight) if method == "pooled" else max(min(differences), -max(differences))
        if rank_value > 0:
            candidates.append(dict(feature=feature, center=center, scale=scale,
                                   weight=weight, rank_value=rank_value))
    if not candidates:
        raise ValueError("no features with positive ranking evidence")
    candidates.sort(key=lambda item: -item["rank_value"])
    return dict(method=method, features=candidates[:max_features])


def score_panel(panel, expression):
    """Apply frozen feature order, centering, scaling and weights."""
    scores = None
    for row in panel["features"]:
        feature = row["feature"]
        if feature not in expression:
            raise ValueError(f"missing fitted feature: {feature}")
        values = list(expression[feature])
        if scores is None:
            scores = [0.0] * len(values)
        _validate_scores(values, len(scores))
        for i, value in enumerate(values):
            scores[i] += row["weight"] * ((value - row["center"]) / row["scale"])
    return scores


def evaluate_ranking(scores, disease, target, negative_groups):
    """Compute pairwise AUROC for the target and each pre-specified negative group."""
    groups = _groups(disease)
    scores = list(scores)
    _validate_scores(scores, sum(map(len, groups.values())))
    negative_groups = _labels(negative_groups, "negative_groups")
    if (target not in groups or len(set(negative_groups)) != len(negative_groups) or
            set(negative_groups) != set(groups) - {target}):
        raise ValueError("evaluation negatives must match the specified groups")
    positive = [scores[i] for i in groups[target]]
    rows = []
    for label in negative_groups:
        negative = sorted(scores[i] for i in groups[label])
        twice_wins = sum(bisect_left(negative, value) + bisect_right(negative, value)
                         for value in positive)
        rows.append(dict(disease=label, n_target=len(positive), n_negative=len(negative),
                         auc=twice_wins / (2 * len(positive) * len(negative))))
    return rows


def _calibration_rank(n, max_fpr, log_beta):
    """Largest descending rank whose binomial lower tail fits the error budget."""
    log_failure = log1p(-max_fpr)
    log_odds = log(max_fpr) - log_failure
    log_mass = log_cdf = n * log_failure
    for rank in range(1, n + 1):
        if log_cdf > log_beta:
            return rank - 1
        log_mass += log(n - rank + 1) - log(rank) + log_odds
        high, low = max(log_cdf, log_mass), min(log_cdf, log_mass)
        log_cdf = high + log1p(exp(low - high))
    return n


def calibrate_panel(scores, disease, negative_groups, max_fpr=0.05, confidence=0.95):
    """Calibrate a frozen score function on independent, negative-only samples."""
    negative_groups = _labels(negative_groups, "negative_groups")
    if len(set(negative_groups)) != len(negative_groups):
        raise ValueError("negative_groups must be unique")
    if not all(_finite(value) and 0 < value < 1 for value in (max_fpr, confidence)):
        raise ValueError("max_fpr and confidence must lie strictly between 0 and 1")
    scores = list(scores)
    if isinstance(disease, str):
        raise ValueError("disease must be a sequence of labels")
    disease = list(disease)
    _validate_scores(scores, len(disease))
    groups = _groups(disease) if disease else {}
    if set(groups).difference(negative_groups):
        raise ValueError("calibration samples must belong to the specified negative groups")
    log_beta = log1p(-confidence) - log(len(negative_groups))
    rows = []
    for label in negative_groups:
        indices = groups.get(label, [])
        n = len(indices)
        rank = _calibration_rank(n, max_fpr, log_beta) if n else 0
        if rank:
            cutoff = sorted((scores[i] for i in indices), reverse=True)[rank - 1]
            status = "ok"
        else:
            cutoff = None
            status = "insufficient_samples" if n else "missing_group"
        rows.append(dict(disease=label, n=n, rank_descending=rank or None,
                         threshold=cutoff, status=status))
    threshold = (max(row["threshold"] for row in rows)
                 if all(row["status"] == "ok" for row in rows) else None)
    return dict(threshold=threshold, comparison=">", by_disease=rows)


def evaluate_panel(scores, disease, target, threshold, comparison=">=", negative_groups=None):
    """Evaluate scores at a fixed threshold, using 95% Wilson intervals."""
    groups = _groups(disease)
    scores = list(scores)
    _validate_scores(scores, sum(map(len, groups.values())))
    if target not in groups or len(groups) < 2 or not _finite(threshold):
        raise ValueError("supply a finite threshold, an observed target and a negative group")
    if negative_groups is not None:
        negative_groups = _labels(negative_groups, "negative_groups")
        expected = set(negative_groups)
        if len(expected) != len(negative_groups) or expected != set(groups) - {target}:
            raise ValueError("evaluation negatives must match the specified groups")
    comparisons = {">=": ge, ">": gt}
    if comparison not in comparisons:
        raise ValueError("comparison must be >= or >")
    is_positive = comparisons[comparison]
    z = 1.959963984540054
    rows = []
    for label, indices in groups.items():
        n = len(indices)
        positives = sum(is_positive(scores[index], threshold) for index in indices)
        rate = positives / n
        denominator = 1 + z * z / n
        center = (rate + z * z / (2 * n)) / denominator
        width = z * sqrt(rate * (1 - rate) / n + z * z / (4 * n * n)) / denominator
        rows.append(dict(disease=label, metric="sensitivity" if label == target else "fpr",
                         n=n, positives=positives, rate=rate, lower=max(0, center - width),
                         upper=min(1, center + width)))
    return dict(by_disease=rows, worst_fpr=max(row["rate"] for row in rows if row["metric"] == "fpr"))
