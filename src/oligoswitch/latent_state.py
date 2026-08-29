"""Pruning likelihood for hard, soft, and source-emission oligomeric tip states."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Mapping

import numpy as np

from .ctmc import transition_matrix, validate_rate_matrix
from .ctmc_inference import stationary_distribution


@dataclass(frozen=True)
class TreeNode:
    name: str
    children: tuple[tuple["TreeNode", float], ...] = ()


@dataclass(frozen=True)
class PruningResult:
    log_likelihood: float
    root_posterior: np.ndarray
    conditional_likelihoods: dict[str, np.ndarray]


def normalize_tip_likelihood(vector: np.ndarray) -> np.ndarray:
    value = np.asarray(vector, dtype=float)
    if value.ndim != 1 or np.any(value < 0) or value.sum() <= 0:
        raise ValueError("Tip likelihood must be a nonnegative nonzero vector")
    return value / value.sum()


def prune_tree(
    root: TreeNode,
    rate_matrix: np.ndarray,
    tip_likelihoods: Mapping[str, np.ndarray],
    root_prior: np.ndarray | None = None,
) -> PruningResult:
    validate_rate_matrix(rate_matrix)
    states = rate_matrix.shape[0]
    prior = stationary_distribution(rate_matrix) if root_prior is None else normalize_tip_likelihood(root_prior)
    if len(prior) != states:
        raise ValueError("Root prior dimension does not match rate matrix")
    cache: dict[str, np.ndarray] = {}
    scales: dict[str, float] = {}

    def visit(node: TreeNode) -> np.ndarray:
        if not node.children:
            if node.name not in tip_likelihoods:
                raise KeyError(f"Missing tip likelihood for {node.name}")
            value = normalize_tip_likelihood(tip_likelihoods[node.name])
            if len(value) != states:
                raise ValueError("Tip likelihood dimension does not match rate matrix")
            cache[node.name] = value
            scales[node.name] = 0.0
            return value
        value = np.ones(states)
        scale = 0.0
        for child, length in node.children:
            child_value = visit(child)
            projected = transition_matrix(rate_matrix, length) @ child_value
            value *= np.maximum(projected, 1e-300)
            scale += scales[child.name]
        normalizer = float(value.sum())
        if normalizer <= 0:
            raise FloatingPointError("Tree likelihood underflow")
        value /= normalizer
        scale += math.log(normalizer)
        cache[node.name] = value
        scales[node.name] = scale
        return value

    root_value = visit(root)
    likelihood = float(np.dot(prior, root_value))
    posterior = prior * root_value
    posterior /= posterior.sum()
    return PruningResult(math.log(max(likelihood, 1e-300)) + scales[root.name], posterior, cache)


def one_hot(state: int, state_count: int = 4) -> np.ndarray:
    vector = np.zeros(state_count)
    vector[state] = 1.0
    return vector


def source_emission_likelihood(
    observations: Mapping[str, int | None],
    emission_matrices: Mapping[str, np.ndarray],
    state_count: int = 4,
) -> np.ndarray:
    likelihood = np.ones(state_count)
    for source, observed in observations.items():
        if observed is None:
            continue
        matrix = np.asarray(emission_matrices[source], dtype=float)
        if matrix.shape[0] != state_count or observed >= matrix.shape[1]:
            raise ValueError("Invalid emission matrix or observation")
        likelihood *= np.maximum(matrix[:, observed], 1e-300)
    return normalize_tip_likelihood(likelihood)


def simulate_noisy_tip_evidence(
    true_states: Mapping[str, int], reliability: float, seed: int, state_count: int = 4
) -> dict[str, np.ndarray]:
    if not 1 / state_count < reliability <= 1:
        raise ValueError("Reliability must exceed chance and not exceed one")
    rng = np.random.default_rng(seed)
    output = {}
    for name, state in true_states.items():
        reported = state if rng.random() < reliability else int(rng.choice([x for x in range(state_count) if x != state]))
        vector = np.full(state_count, (1 - reliability) / (state_count - 1))
        vector[reported] = reliability
        output[name] = vector
    return output

