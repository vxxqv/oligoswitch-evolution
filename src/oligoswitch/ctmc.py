"""Small-state continuous-time Markov chain utilities."""

from __future__ import annotations

import math

import numpy as np


def validate_rate_matrix(rate_matrix: np.ndarray, atol: float = 1e-10) -> None:
    matrix = np.asarray(rate_matrix, dtype=float)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("Rate matrix must be square")
    if np.any(np.diag(matrix) > atol):
        raise ValueError("Rate-matrix diagonal entries must be non-positive")
    off_diagonal = matrix.copy()
    np.fill_diagonal(off_diagonal, 0.0)
    if np.any(off_diagonal < -atol):
        raise ValueError("Off-diagonal transition rates must be non-negative")
    if not np.allclose(matrix.sum(axis=1), 0.0, atol=atol):
        raise ValueError("Each rate-matrix row must sum to zero")


def equal_rates(state_count: int, rate: float) -> np.ndarray:
    if state_count < 2 or rate <= 0:
        raise ValueError("state_count must be at least two and rate must be positive")
    matrix = np.full((state_count, state_count), rate, dtype=float)
    np.fill_diagonal(matrix, -(state_count - 1) * rate)
    return matrix


def transition_matrix(
    rate_matrix: np.ndarray,
    time: float,
    tolerance: float = 1e-14,
    maximum_terms: int = 100000,
) -> np.ndarray:
    validate_rate_matrix(rate_matrix)
    if time < 0:
        raise ValueError("Time must be non-negative")
    matrix = np.asarray(rate_matrix, dtype=float)
    if time == 0:
        return np.eye(matrix.shape[0])
    uniformization_rate = float(np.max(-np.diag(matrix)))
    if uniformization_rate == 0:
        return np.eye(matrix.shape[0])
    embedded = np.eye(matrix.shape[0]) + matrix / uniformization_rate
    mean = uniformization_rate * time
    weight = math.exp(-mean)
    result = weight * np.eye(matrix.shape[0])
    power = np.eye(matrix.shape[0])
    cumulative = weight
    for term in range(1, maximum_terms + 1):
        power = power @ embedded
        weight *= mean / term
        result += weight * power
        cumulative += weight
        if 1.0 - cumulative < tolerance:
            break
    else:
        raise RuntimeError("Uniformization series did not converge")
    result[result < 0] = 0.0
    return result / result.sum(axis=1, keepdims=True)
