"""Interpretable logistic modeling with family-held-out evaluation."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np

from .statistics import average_precision, expected_calibration_error, roc_auc


@dataclass(frozen=True)
class LogisticFit:
    intercept: float
    coefficients: np.ndarray
    mean: np.ndarray
    scale: np.ndarray
    iterations: int
    converged: bool


def _sigmoid(values: np.ndarray) -> np.ndarray:
    positive = values >= 0
    result = np.empty_like(values, dtype=float)
    result[positive] = 1.0 / (1.0 + np.exp(-values[positive]))
    exponential = np.exp(values[~positive])
    result[~positive] = exponential / (1.0 + exponential)
    return result


def fit_logistic(
    features: np.ndarray,
    labels: Sequence[int],
    l2_penalty: float = 1.0,
    maximum_iterations: int = 200,
    tolerance: float = 1e-8,
) -> LogisticFit:
    x = np.asarray(features, dtype=float)
    y = np.asarray(labels, dtype=float)
    if x.ndim != 2 or y.shape != (x.shape[0],) or len(np.unique(y)) != 2:
        raise ValueError("features must be 2D and labels must contain two classes")
    mean = x.mean(axis=0)
    scale = x.std(axis=0)
    scale[scale == 0] = 1.0
    standardized = (x - mean) / scale
    design = np.column_stack([np.ones(x.shape[0]), standardized])
    coefficients = np.zeros(design.shape[1], dtype=float)
    penalty = np.diag([0.0] + [l2_penalty] * x.shape[1])
    converged = False
    for iteration in range(1, maximum_iterations + 1):
        probability = np.clip(_sigmoid(design @ coefficients), 1e-8, 1 - 1e-8)
        weights = probability * (1.0 - probability)
        gradient = design.T @ (y - probability) - penalty @ coefficients
        information = design.T @ (design * weights[:, None]) + penalty
        try:
            step = np.linalg.solve(information, gradient)
        except np.linalg.LinAlgError:
            step = np.linalg.pinv(information) @ gradient
        coefficients += step
        if float(np.max(np.abs(step))) < tolerance:
            converged = True
            break
    return LogisticFit(
        float(coefficients[0]), coefficients[1:].copy(), mean, scale, iteration, converged
    )


def predict_probability(fit: LogisticFit, features: np.ndarray) -> np.ndarray:
    x = np.asarray(features, dtype=float)
    standardized = (x - fit.mean) / fit.scale
    return _sigmoid(fit.intercept + standardized @ fit.coefficients)


def grouped_folds(groups: Sequence[str], fold_count: int = 5, seed: int = 1) -> list[tuple[np.ndarray, np.ndarray]]:
    values = np.asarray(groups, dtype=object)
    unique = np.array(sorted(set(groups)), dtype=object)
    if fold_count < 2 or unique.size < fold_count:
        raise ValueError("fold count must be at least two and no larger than group count")
    generator = np.random.default_rng(seed)
    generator.shuffle(unique)
    folds = []
    for fold in range(fold_count):
        test_groups = set(unique[fold::fold_count])
        test = np.flatnonzero(np.array([group in test_groups for group in values]))
        train = np.flatnonzero(np.array([group not in test_groups for group in values]))
        folds.append((train, test))
    return folds


def cross_validated_predictions(
    features: np.ndarray,
    labels: Sequence[int],
    groups: Sequence[str],
    fold_count: int = 5,
    seed: int = 1,
    l2_penalty: float = 1.0,
) -> np.ndarray:
    x = np.asarray(features, dtype=float)
    y = np.asarray(labels, dtype=int)
    probability = np.full(y.shape, np.nan, dtype=float)
    for train, test in grouped_folds(groups, fold_count, seed):
        fit = fit_logistic(x[train], y[train], l2_penalty=l2_penalty)
        probability[test] = predict_probability(fit, x[test])
    if np.any(~np.isfinite(probability)):
        raise RuntimeError("grouped cross-validation left observations unpredicted")
    return probability


def binary_metrics(labels: Sequence[int], probabilities: Sequence[float]) -> dict[str, float]:
    y = np.asarray(labels, dtype=int)
    p = np.asarray(probabilities, dtype=float)
    prediction = (p >= 0.5).astype(int)
    sensitivity = np.mean(prediction[y == 1] == 1)
    specificity = np.mean(prediction[y == 0] == 0)
    return {
        "roc_auc": roc_auc(y, p),
        "average_precision": average_precision(y, p),
        "balanced_accuracy": float(0.5 * (sensitivity + specificity)),
        "brier_score": float(np.mean((p - y) ** 2)),
        "calibration_error": expected_calibration_error(y, p),
    }
