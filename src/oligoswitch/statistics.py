"""Dependency-light statistical utilities used by the validation workflows."""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence

import numpy as np


def benjamini_hochberg(p_values: Sequence[float]) -> np.ndarray:
    """Return monotone Benjamini-Hochberg adjusted p values."""
    values = np.asarray(p_values, dtype=float)
    if values.ndim != 1 or np.any((values < 0) | (values > 1)):
        raise ValueError("p values must be a one-dimensional array in [0, 1]")
    if values.size == 0:
        return values.copy()
    order = np.argsort(values)
    ranked = values[order]
    adjusted = ranked * values.size / np.arange(1, values.size + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def percentile_interval(values: Sequence[float], confidence: float = 0.95) -> tuple[float, float]:
    samples = np.asarray(values, dtype=float)
    if samples.size == 0 or not 0 < confidence < 1:
        raise ValueError("values must be non-empty and confidence must lie in (0, 1)")
    alpha = (1.0 - confidence) / 2.0
    return float(np.quantile(samples, alpha)), float(np.quantile(samples, 1.0 - alpha))


def bootstrap_interval(
    values: Sequence[float],
    statistic: Callable[[np.ndarray], float] = np.mean,
    draws: int = 2000,
    seed: int = 1,
    confidence: float = 0.95,
) -> tuple[float, float]:
    samples = np.asarray(values, dtype=float)
    if samples.ndim != 1 or samples.size == 0 or draws < 100:
        raise ValueError("values must be one-dimensional and draws must be at least 100")
    generator = np.random.default_rng(seed)
    estimates = np.empty(draws, dtype=float)
    for index in range(draws):
        estimates[index] = statistic(generator.choice(samples, size=samples.size, replace=True))
    return percentile_interval(estimates, confidence)


def expected_calibration_error(
    y_true: Sequence[int], probabilities: Sequence[float], bins: int = 10
) -> float:
    truth = np.asarray(y_true, dtype=float)
    probability = np.asarray(probabilities, dtype=float)
    if truth.shape != probability.shape or truth.size == 0 or bins < 2:
        raise ValueError("truth and probabilities must have equal non-empty shape")
    if np.any((probability < 0) | (probability > 1)):
        raise ValueError("probabilities must lie in [0, 1]")
    boundaries = np.linspace(0.0, 1.0, bins + 1)
    error = 0.0
    for index in range(bins):
        if index == bins - 1:
            selected = (probability >= boundaries[index]) & (probability <= boundaries[index + 1])
        else:
            selected = (probability >= boundaries[index]) & (probability < boundaries[index + 1])
        if np.any(selected):
            error += np.mean(selected) * abs(np.mean(truth[selected]) - np.mean(probability[selected]))
    return float(error)


def average_precision(y_true: Sequence[int], probabilities: Sequence[float]) -> float:
    truth = np.asarray(y_true, dtype=int)
    probability = np.asarray(probabilities, dtype=float)
    if truth.shape != probability.shape or truth.size == 0 or not np.any(truth == 1):
        raise ValueError("inputs must align and include at least one positive")
    order = np.argsort(-probability, kind="stable")
    sorted_truth = truth[order]
    cumulative_positive = np.cumsum(sorted_truth == 1)
    precision = cumulative_positive / np.arange(1, truth.size + 1)
    return float(np.sum(precision[sorted_truth == 1]) / np.sum(truth == 1))


def roc_auc(y_true: Sequence[int], probabilities: Sequence[float]) -> float:
    truth = np.asarray(y_true, dtype=int)
    probability = np.asarray(probabilities, dtype=float)
    positives = probability[truth == 1]
    negatives = probability[truth == 0]
    if positives.size == 0 or negatives.size == 0:
        raise ValueError("both classes are required")
    comparisons = positives[:, None] - negatives[None, :]
    return float(np.mean(comparisons > 0) + 0.5 * np.mean(comparisons == 0))


def aicc(log_likelihood: float, parameters: int, observations: int) -> float:
    if parameters < 1 or observations <= parameters + 1:
        return math.inf
    aic = 2 * parameters - 2 * log_likelihood
    return float(aic + 2 * parameters * (parameters + 1) / (observations - parameters - 1))


def bic(log_likelihood: float, parameters: int, observations: int) -> float:
    if parameters < 1 or observations < 1:
        raise ValueError("positive parameter and observation counts are required")
    return float(parameters * math.log(observations) - 2 * log_likelihood)
