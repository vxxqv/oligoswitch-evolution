"""Free-energy surfaces from sampled collective variables."""

from __future__ import annotations

import numpy as np


def free_energy_2d(
    x: np.ndarray,
    y: np.ndarray,
    bins: int | tuple[int, int] = 40,
    temperature_kelvin: float = 300.0,
    pseudocount: float = 0.5,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if len(x) != len(y) or len(x) == 0:
        raise ValueError("Collective-variable arrays must be non-empty and equal in length")
    if temperature_kelvin <= 0 or pseudocount <= 0:
        raise ValueError("Temperature and pseudocount must be positive")
    counts, x_edges, y_edges = np.histogram2d(x, y, bins=bins)
    probability = (counts + pseudocount) / np.sum(counts + pseudocount)
    gas_constant_kj = 0.00831446261815324
    energy = -gas_constant_kj * temperature_kelvin * np.log(probability)
    energy -= np.nanmin(energy)
    return x_edges, y_edges, energy
