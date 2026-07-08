"""Physically interpretable collective variables for oligomer simulations."""

from __future__ import annotations

import numpy as np


def center_of_mass(coordinates: np.ndarray, masses: np.ndarray | None = None) -> np.ndarray:
    xyz = np.asarray(coordinates, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or xyz.shape[0] == 0:
        raise ValueError("coordinates must have shape (n, 3)")
    if masses is None:
        return xyz.mean(axis=0)
    weights = np.asarray(masses, dtype=float)
    if weights.shape != (xyz.shape[0],) or np.any(weights <= 0):
        raise ValueError("masses must be positive and match coordinates")
    return np.average(xyz, axis=0, weights=weights)


def intersubunit_distance(first: np.ndarray, second: np.ndarray) -> float:
    return float(np.linalg.norm(center_of_mass(first) - center_of_mass(second)))


def opening_angle(reference: np.ndarray, first: np.ndarray, second: np.ndarray) -> float:
    origin = np.asarray(reference, dtype=float)
    vector_a = np.asarray(first, dtype=float) - origin
    vector_b = np.asarray(second, dtype=float) - origin
    denominator = np.linalg.norm(vector_a) * np.linalg.norm(vector_b)
    if denominator == 0:
        raise ValueError("opening-angle vectors must be non-zero")
    cosine = np.clip(np.dot(vector_a, vector_b) / denominator, -1.0, 1.0)
    return float(np.degrees(np.arccos(cosine)))


def native_contact_fraction(distances: np.ndarray, native_contacts: np.ndarray, cutoff: float = 5.0) -> float:
    values = np.asarray(distances, dtype=float)
    native = np.asarray(native_contacts, dtype=bool)
    if values.shape != native.shape or not np.any(native) or cutoff <= 0:
        raise ValueError("distances/native mask must align and contain native contacts")
    return float(np.mean(values[native] <= cutoff))


def basin_minimum(x_edges: np.ndarray, y_edges: np.ndarray, energy: np.ndarray) -> tuple[float, float, float]:
    if energy.shape != (len(x_edges) - 1, len(y_edges) - 1):
        raise ValueError("energy grid and edges do not match")
    index = np.unravel_index(np.argmin(energy), energy.shape)
    x = 0.5 * (x_edges[index[0]] + x_edges[index[0] + 1])
    y = 0.5 * (y_edges[index[1]] + y_edges[index[1] + 1])
    return float(x), float(y), float(energy[index])
