"""Endpoint-conditioned CTMC stochastic mapping by uniformization."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

import numpy as np

from .ctmc import validate_rate_matrix


@dataclass(frozen=True)
class StateChange:
    time: float
    from_state: int
    to_state: int


@dataclass(frozen=True)
class StochasticMap:
    start_state: int
    end_state: int
    branch_length: float
    changes: tuple[StateChange, ...]
    dwell_times: tuple[float, ...]
    virtual_jump_count: int


def _conditional_jump_count_weights(
    embedded: np.ndarray,
    poisson_mean: float,
    start: int,
    end: int,
    tolerance: float,
    maximum_jumps: int,
) -> np.ndarray:
    state_count = embedded.shape[0]
    power = np.eye(state_count)
    poisson = math.exp(-poisson_mean)
    weights = []
    cumulative_poisson = 0.0
    for jumps in range(maximum_jumps + 1):
        if jumps > 0:
            power = power @ embedded
            poisson *= poisson_mean / jumps
        weights.append(poisson * power[start, end])
        cumulative_poisson += poisson
        if jumps > poisson_mean and 1.0 - cumulative_poisson < tolerance:
            break
    result = np.asarray(weights, dtype=float)
    if result.sum() <= 0:
        raise RuntimeError("conditional path probability underflowed")
    return result / result.sum()


def sample_conditional_map(
    rate_matrix: np.ndarray,
    branch_length: float,
    start_state: int,
    end_state: int,
    generator: np.random.Generator,
    tolerance: float = 1e-12,
    maximum_jumps: int = 10000,
) -> StochasticMap:
    """Sample a CTMC history conditional on both endpoint states."""
    validate_rate_matrix(rate_matrix)
    if branch_length <= 0:
        raise ValueError("branch length must be positive")
    matrix = np.asarray(rate_matrix, dtype=float)
    state_count = matrix.shape[0]
    if not 0 <= start_state < state_count or not 0 <= end_state < state_count:
        raise ValueError("endpoint state is outside the rate-matrix state space")
    omega = float(np.max(-np.diag(matrix)))
    if omega == 0:
        if start_state != end_state:
            raise ValueError("an absorbing chain cannot connect distinct endpoints")
        return StochasticMap(start_state, end_state, branch_length, (), (branch_length,) + (0.0,) * (state_count - 1), 0)
    embedded = np.eye(state_count) + matrix / omega
    weights = _conditional_jump_count_weights(
        embedded, omega * branch_length, start_state, end_state, tolerance, maximum_jumps
    )
    jumps = int(generator.choice(len(weights), p=weights))
    powers = [np.eye(state_count)]
    for _ in range(jumps):
        powers.append(powers[-1] @ embedded)
    states = [start_state]
    current = start_state
    for step in range(jumps):
        remaining = jumps - step - 1
        probability = embedded[current, :] * powers[remaining][:, end_state]
        total = probability.sum()
        if total <= 0:
            raise RuntimeError("failed to bridge endpoint-conditioned CTMC path")
        current = int(generator.choice(state_count, p=probability / total))
        states.append(current)
    if states[-1] != end_state:
        raise RuntimeError("endpoint-conditioned sampler failed its endpoint invariant")
    times = np.sort(generator.uniform(0.0, branch_length, size=jumps))
    changes: list[StateChange] = []
    dwell = np.zeros(state_count, dtype=float)
    previous_time = 0.0
    previous_state = states[0]
    for time, state in zip(times, states[1:], strict=True):
        dwell[previous_state] += float(time - previous_time)
        if state != previous_state:
            changes.append(StateChange(float(time), previous_state, state))
        previous_time = float(time)
        previous_state = state
    dwell[previous_state] += branch_length - previous_time
    return StochasticMap(
        start_state,
        end_state,
        branch_length,
        tuple(changes),
        tuple(float(value) for value in dwell),
        jumps,
    )


def summarize_maps(maps: Sequence[StochasticMap], state_count: int) -> dict[str, np.ndarray]:
    if not maps:
        raise ValueError("at least one map is required")
    counts = np.zeros((len(maps), state_count, state_count), dtype=float)
    dwell = np.zeros((len(maps), state_count), dtype=float)
    for map_index, mapping in enumerate(maps):
        dwell[map_index] = mapping.dwell_times
        for change in mapping.changes:
            counts[map_index, change.from_state, change.to_state] += 1
    return {
        "mean_transition_counts": counts.mean(axis=0),
        "lower_transition_counts": np.quantile(counts, 0.025, axis=0),
        "upper_transition_counts": np.quantile(counts, 0.975, axis=0),
        "mean_dwell_times": dwell.mean(axis=0),
        "lower_dwell_times": np.quantile(dwell, 0.025, axis=0),
        "upper_dwell_times": np.quantile(dwell, 0.975, axis=0),
    }


def running_summary(values: Sequence[float], checkpoints: Sequence[int]) -> list[tuple[int, float, float]]:
    array = np.asarray(values, dtype=float)
    output = []
    for count in checkpoints:
        if count < 2 or count > array.size:
            continue
        sample = array[:count]
        standard_error = float(np.std(sample, ddof=1) / math.sqrt(count))
        output.append((count, float(np.mean(sample)), 1.96 * standard_error))
    return output
