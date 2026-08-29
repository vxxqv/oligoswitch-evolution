"""Defensible topology and symmetry heuristics for homomeric assemblies."""

from __future__ import annotations

from dataclasses import dataclass

from .assembly_graphs import AssemblyGraph, topology_features


@dataclass(frozen=True)
class SymmetryCall:
    topology_class: str
    point_group_proxy: str
    confidence: str
    rationale: str


def classify_symmetry(graph: AssemblyGraph) -> SymmetryCall:
    f = topology_features(graph)
    n, m = int(f["node_count"]), int(f["edge_count"])
    degree = graph.degree_sequence()
    if n == 1:
        return SymmetryCall("monomer", "C1", "high", "one chain")
    if n == 2 and m == 1:
        return SymmetryCall("single-interface dimer", "C2", "high", "two chains and one interface")
    if n >= 3 and degree == tuple([2] * n) and m == n:
        return SymmetryCall("cyclic ring", f"C{n}", "moderate", "connected degree-two cycle")
    if n == 4 and degree == (3, 3, 3, 3):
        return SymmetryCall("fully connected tetramer", "T-like", "low", "complete four-node graph")
    if n == 4 and degree == (2, 2, 1, 1):
        return SymmetryCall("dimer-of-dimers chain", "D2-like", "moderate", "two strong subcomplexes linked by secondary interfaces")
    if n == 4 and degree == (2, 2, 2, 2):
        return SymmetryCall("tetrameric ring", "C4-like", "moderate", "four-node cycle")
    if len(set(degree)) == 1 and n > 2:
        return SymmetryCall("regular homomer", "undetermined", "low", "regular interface graph without geometric axis fitting")
    return SymmetryCall("irregular or symmetry-broken", "undetermined", "low", "nonregular interface graph")


def transition_mechanism(first: AssemblyGraph, second: AssemblyGraph) -> str:
    f1, f2 = topology_features(first), topology_features(second)
    if f2["node_count"] > f1["node_count"] and f2["edge_count"] > f1["edge_count"]:
        if f2["cycle_rank"] > f1["cycle_rank"]:
            return "ring closure or higher-order interface gain"
        return "interface gain"
    if f2["node_count"] < f1["node_count"] or f2["edge_count"] < f1["edge_count"]:
        return "interface loss"
    if first.degree_sequence() != second.degree_sequence():
        return "topology reorganization or symmetry breaking"
    return "topology retained; test interface reorientation"

