"""Leakage-safe grouped evaluation utilities."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Iterable, Sequence


@dataclass(frozen=True)
class GroupFold:
    held_out_group: str
    train_indices: tuple[int, ...]
    test_indices: tuple[int, ...]


def leave_one_group_out(groups: Sequence[str]) -> list[GroupFold]:
    if not groups:
        raise ValueError("At least one observation is required")
    folds = []
    for group in sorted(set(groups)):
        test = tuple(index for index, value in enumerate(groups) if value == group)
        train = tuple(index for index, value in enumerate(groups) if value != group)
        if not train:
            continue
        folds.append(GroupFold(group, train, test))
    return folds


def balanced_accuracy(y_true: Iterable[str], y_pred: Iterable[str]) -> float:
    truth = list(y_true)
    prediction = list(y_pred)
    if len(truth) != len(prediction) or not truth:
        raise ValueError("Truth and prediction must be non-empty and equal in length")
    totals = Counter(truth)
    correct = Counter(t for t, p in zip(truth, prediction, strict=True) if t == p)
    return sum(correct[label] / totals[label] for label in totals) / len(totals)


def macro_f1(y_true: Iterable[str], y_pred: Iterable[str]) -> float:
    truth = list(y_true)
    prediction = list(y_pred)
    labels = sorted(set(truth) | set(prediction))
    values = []
    for label in labels:
        true_positive = sum(t == label and p == label for t, p in zip(truth, prediction, strict=True))
        false_positive = sum(t != label and p == label for t, p in zip(truth, prediction, strict=True))
        false_negative = sum(t == label and p != label for t, p in zip(truth, prediction, strict=True))
        denominator = 2 * true_positive + false_positive + false_negative
        values.append(0.0 if denominator == 0 else 2 * true_positive / denominator)
    return sum(values) / len(values)
