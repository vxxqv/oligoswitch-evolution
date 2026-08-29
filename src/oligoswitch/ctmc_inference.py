"""Simulation and likelihood comparison for oligomeric-state CTMC models."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

import numpy as np

from .ctmc import transition_matrix, validate_rate_matrix
from .statistics import aicc, bic


@dataclass(frozen=True)
class BranchObservation:
    start_state: int
    end_state: int
    branch_length: float


@dataclass(frozen=True)
class CTMCFit:
    model: str
    scale: float
    log_likelihood: float
    parameter_count: int
    aicc: float
    bic: float


def stepwise_template() -> np.ndarray:
    """M-D-T-H template with adjacent transitions only."""
    matrix = np.array(
        [
            [0.0, 1.00, 0.0, 0.0],
            [0.55, 0.0, 0.85, 0.0],
            [0.0, 0.65, 0.0, 0.50],
            [0.0, 0.0, 0.45, 0.0],
        ],
        dtype=float,
    )
    np.fill_diagonal(matrix, -matrix.sum(axis=1))
    return matrix


def equal_rates_template(state_count: int = 4) -> np.ndarray:
    matrix = np.ones((state_count, state_count), dtype=float)
    np.fill_diagonal(matrix, 0.0)
    np.fill_diagonal(matrix, -matrix.sum(axis=1))
    return matrix


def adjacent_plus_rare_jump_template() -> np.ndarray:
    matrix = stepwise_template().copy()
    np.fill_diagonal(matrix, 0.0)
    matrix[0, 2] = 0.08
    matrix[2, 0] = 0.04
    matrix[1, 3] = 0.10
    matrix[3, 1] = 0.06
    np.fill_diagonal(matrix, -matrix.sum(axis=1))
    return matrix


def stationary_distribution(rate_matrix: np.ndarray) -> np.ndarray:
    validate_rate_matrix(rate_matrix)
    matrix = np.asarray(rate_matrix, dtype=float)
    system = np.vstack([matrix.T[:-1], np.ones(matrix.shape[0])])
    target = np.concatenate([np.zeros(matrix.shape[0] - 1), [1.0]])
    distribution = np.linalg.solve(system, target)
    distribution[distribution < 0] = 0.0
    return distribution / distribution.sum()


def simulate_branches(
    rate_matrix: np.ndarray,
    count: int,
    seed: int,
    minimum_length: float = 0.05,
    maximum_length: float = 2.0,
) -> list[BranchObservation]:
    validate_rate_matrix(rate_matrix)
    if count < 1 or minimum_length <= 0 or maximum_length <= minimum_length:
        raise ValueError("invalid simulation dimensions")
    generator = np.random.default_rng(seed)
    stationary = stationary_distribution(rate_matrix)
    observations = []
    for _ in range(count):
        length = float(np.exp(generator.uniform(math.log(minimum_length), math.log(maximum_length))))
        start = int(generator.choice(len(stationary), p=stationary))
        probability = transition_matrix(rate_matrix, length)[start]
        end = int(generator.choice(len(stationary), p=probability))
        observations.append(BranchObservation(start, end, length))
    return observations


def log_likelihood(template: np.ndarray, scale: float, observations: Sequence[BranchObservation]) -> float:
    if scale <= 0:
        return -math.inf
    cache: dict[float, np.ndarray] = {}
    total = 0.0
    for observation in observations:
        key = round(observation.branch_length, 12)
        if key not in cache:
            cache[key] = transition_matrix(template * scale, observation.branch_length)
        probability = float(cache[key][observation.start_state, observation.end_state])
        total += math.log(max(probability, 1e-300))
    return total


def fit_scaled_template(
    name: str,
    template: np.ndarray,
    observations: Sequence[BranchObservation],
    log_scale_bounds: tuple[float, float] = (-6.0, 3.0),
    iterations: int = 80,
) -> CTMCFit:
    """Maximize a one-dimensional rate scale by golden-section search."""
    validate_rate_matrix(template)
    if not observations:
        raise ValueError("observations are required")
    lower, upper = log_scale_bounds
    ratio = (math.sqrt(5.0) - 1.0) / 2.0
    left = upper - ratio * (upper - lower)
    right = lower + ratio * (upper - lower)
    left_value = log_likelihood(template, math.exp(left), observations)
    right_value = log_likelihood(template, math.exp(right), observations)
    for _ in range(iterations):
        if left_value > right_value:
            upper, right, right_value = right, left, left_value
            left = upper - ratio * (upper - lower)
            left_value = log_likelihood(template, math.exp(left), observations)
        else:
            lower, left, left_value = left, right, right_value
            right = lower + ratio * (upper - lower)
            right_value = log_likelihood(template, math.exp(right), observations)
    optimum = (lower + upper) / 2.0
    scale = math.exp(optimum)
    likelihood = log_likelihood(template, scale, observations)
    return CTMCFit(
        name,
        scale,
        likelihood,
        1,
        aicc(likelihood, 1, len(observations)),
        bic(likelihood, 1, len(observations)),
    )


def empirical_transition_counts(observations: Sequence[BranchObservation], state_count: int = 4) -> np.ndarray:
    counts = np.zeros((state_count, state_count), dtype=int)
    for observation in observations:
        counts[observation.start_state, observation.end_state] += 1
    return counts
