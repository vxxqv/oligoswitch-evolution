"""Transparent Monte Carlo scoring of mutational orders."""

from __future__ import annotations

import itertools
import math
import random
from dataclasses import dataclass
from typing import Callable, Sequence


@dataclass(frozen=True)
class PathScore:
    order: tuple[str, ...]
    cumulative_penalty: float
    bottleneck_penalty: float
    accessibility: float


def sample_orders(mutations: Sequence[str], draws: int, seed: int) -> list[tuple[str, ...]]:
    if len(set(mutations)) != len(mutations):
        raise ValueError("Mutation identifiers must be unique")
    if len(mutations) <= 8 and math.factorial(len(mutations)) <= draws:
        return list(itertools.permutations(mutations))
    generator = random.Random(seed)
    orders: set[tuple[str, ...]] = set()
    target = min(draws, math.factorial(len(mutations)))
    while len(orders) < target:
        shuffled = list(mutations)
        generator.shuffle(shuffled)
        orders.add(tuple(shuffled))
    return sorted(orders)


def score_order(
    order: Sequence[str],
    state_penalty: Callable[[tuple[str, ...]], float],
    penalty_scale: float = 1.0,
) -> PathScore:
    penalties = [state_penalty(tuple(order[:step])) for step in range(1, len(order) + 1)]
    cumulative = float(sum(penalties))
    bottleneck = float(max(penalties, default=0.0))
    return PathScore(tuple(order), cumulative, bottleneck, math.exp(-penalty_scale * cumulative))
