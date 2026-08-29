"""Whole-assembly interface graphs without external graph dependencies."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from hashlib import sha256
from itertools import combinations, permutations
import json

import numpy as np

from .interfaces import InterfaceFeatures, all_interfaces
from .pdbio import Atom, atoms_by_chain


@dataclass(frozen=True)
class AssemblyEdge:
    chain_a: str
    chain_b: str
    residue_contacts: int
    atom_contacts: int
    minimum_distance: float
    hydrophobic_fraction: float
    charged_fraction: float
    polar_fraction: float
    confidence_tier: str


@dataclass(frozen=True)
class AssemblyGraph:
    nodes: tuple[str, ...]
    edges: tuple[AssemblyEdge, ...]

    def adjacency(self, weighted: bool = False) -> np.ndarray:
        index = {node: i for i, node in enumerate(self.nodes)}
        matrix = np.zeros((len(self.nodes), len(self.nodes)), dtype=float)
        for edge in self.edges:
            value = float(edge.residue_contacts if weighted else 1.0)
            i, j = index[edge.chain_a], index[edge.chain_b]
            matrix[i, j] = matrix[j, i] = value
        return matrix

    def degree_sequence(self) -> tuple[int, ...]:
        return tuple(int(value) for value in sorted(self.adjacency().sum(axis=1).astype(int), reverse=True))

    def canonical_hash(self) -> str:
        payload = {
            "node_count": len(self.nodes),
            "degree_sequence": self.degree_sequence(),
            "edge_contacts": sorted(edge.residue_contacts for edge in self.edges),
        }
        return sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()

    def to_dict(self) -> dict[str, object]:
        return {"nodes": list(self.nodes), "edges": [asdict(edge) for edge in self.edges]}


def build_assembly_graph(
    atoms: list[Atom], cutoff: float = 5.0, minimum_residue_contacts: int = 3
) -> AssemblyGraph:
    nodes = tuple(sorted(atoms_by_chain(atoms)))
    edges = []
    for feature in all_interfaces(atoms, cutoff=cutoff):
        if feature.residue_contacts < minimum_residue_contacts:
            continue
        edges.append(_edge_from_feature(feature))
    return AssemblyGraph(nodes, tuple(sorted(edges, key=lambda e: (e.chain_a, e.chain_b))))


def _edge_from_feature(feature: InterfaceFeatures) -> AssemblyEdge:
    if feature.residue_contacts >= 25:
        tier = "strong"
    elif feature.residue_contacts >= 10:
        tier = "moderate"
    else:
        tier = "weak"
    return AssemblyEdge(
        feature.chain_a,
        feature.chain_b,
        feature.residue_contacts,
        feature.atom_contacts,
        feature.minimum_atom_distance,
        feature.hydrophobic_fraction,
        feature.charged_fraction,
        feature.polar_fraction,
        tier,
    )


def topology_features(graph: AssemblyGraph) -> dict[str, float | int | str]:
    n = len(graph.nodes)
    m = len(graph.edges)
    adjacency = graph.adjacency()
    degrees = adjacency.sum(axis=1) if n else np.array([])
    components = _component_count(adjacency)
    cyclomatic = m - n + components
    return {
        "node_count": n,
        "edge_count": m,
        "component_count": components,
        "cycle_rank": max(cyclomatic, 0),
        "mean_degree": float(degrees.mean()) if n else 0.0,
        "degree_variance": float(degrees.var()) if n else 0.0,
        "contact_weight": int(sum(edge.residue_contacts for edge in graph.edges)),
        "canonical_hash": graph.canonical_hash(),
    }


def _component_count(adjacency: np.ndarray) -> int:
    if not len(adjacency):
        return 0
    unseen = set(range(len(adjacency)))
    count = 0
    while unseen:
        count += 1
        stack = [unseen.pop()]
        while stack:
            current = stack.pop()
            neighbors = set(np.where(adjacency[current] > 0)[0]) & unseen
            unseen -= neighbors
            stack.extend(neighbors)
    return count


def graph_edit_distance(first: AssemblyGraph, second: AssemblyGraph) -> float:
    """Small-graph edit distance minimized over node permutations.

    The cost is normalized edge disagreement plus a chain-count penalty. For assemblies
    larger than eight chains, a degree-sorted deterministic approximation is used.
    """
    n = max(len(first.nodes), len(second.nodes))
    if n == 0:
        return 0.0
    a = np.zeros((n, n), dtype=int)
    b = np.zeros((n, n), dtype=int)
    x, y = first.adjacency(), second.adjacency()
    a[: x.shape[0], : x.shape[1]] = x > 0
    b[: y.shape[0], : y.shape[1]] = y > 0
    if n <= 8:
        indices = range(n)
        disagreement = min(
            np.abs(a - b[np.ix_(perm, perm)]).sum() / 2 for perm in permutations(indices)
        )
    else:
        order_a = np.argsort(-a.sum(axis=1))
        order_b = np.argsort(-b.sum(axis=1))
        disagreement = np.abs(a[np.ix_(order_a, order_a)] - b[np.ix_(order_b, order_b)]).sum() / 2
    possible = max(n * (n - 1) / 2, 1)
    return float(disagreement / possible + abs(len(first.nodes) - len(second.nodes)) / n)
