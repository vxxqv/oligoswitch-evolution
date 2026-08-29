"""Structured orthogonal solution-state evidence and conservative soft labels."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np


STATE_ORDER = ("M", "D", "T", "H")


@dataclass(frozen=True)
class SolutionEvidence:
    family: str
    accession: str
    method: str
    reported_state: str
    concentration: str
    conditions: str
    citation_doi: str
    independence_channel: str = "solution"
    quality: str = "moderate"


QUALITY_RELIABILITY = {"high": 0.94, "moderate": 0.82, "low": 0.65}


def evidence_vector(state: str, quality: str = "moderate", state_order: tuple[str, ...] = STATE_ORDER) -> np.ndarray:
    if state not in state_order:
        raise ValueError(f"Unknown state {state}")
    reliability = QUALITY_RELIABILITY[quality]
    vector = np.full(len(state_order), (1.0 - reliability) / (len(state_order) - 1))
    vector[state_order.index(state)] = reliability
    return vector


def combine_independent_channels(vectors: Iterable[np.ndarray], floor: float = 1e-12) -> np.ndarray:
    values = [np.asarray(vector, dtype=float) for vector in vectors]
    if not values:
        raise ValueError("At least one evidence vector is required")
    combined = np.ones_like(values[0])
    for vector in values:
        if vector.shape != combined.shape or np.any(vector < 0):
            raise ValueError("Evidence vectors must have matching nonnegative shape")
        combined *= np.maximum(vector, floor)
    return combined / combined.sum()


def grouped_structure_vector(vectors: Iterable[np.ndarray]) -> np.ndarray:
    """Average correlated structure-derived sources instead of multiplying them."""
    values = np.vstack([np.asarray(vector, dtype=float) for vector in vectors])
    mean = values.mean(axis=0)
    return mean / mean.sum()

