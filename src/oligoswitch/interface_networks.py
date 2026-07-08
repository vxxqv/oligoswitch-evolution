"""Residue-contact graph descriptors without a graph-library dependency."""

from __future__ import annotations

from collections import deque
from collections.abc import Iterable


Edge = tuple[str, str]


def adjacency(edges: Iterable[Edge]) -> dict[str, set[str]]:
    graph: dict[str, set[str]] = {}
    for first, second in edges:
        if first == second:
            continue
        graph.setdefault(first, set()).add(second)
        graph.setdefault(second, set()).add(first)
    return graph


def degree_centrality(edges: Iterable[Edge]) -> dict[str, float]:
    graph = adjacency(edges)
    denominator = max(1, len(graph) - 1)
    return {node: len(neighbors) / denominator for node, neighbors in graph.items()}


def betweenness_centrality(edges: Iterable[Edge]) -> dict[str, float]:
    """Brandes betweenness for an undirected, unweighted residue graph."""
    graph = adjacency(edges)
    centrality = dict.fromkeys(graph, 0.0)
    for source in graph:
        stack: list[str] = []
        predecessors = {node: [] for node in graph}
        paths = dict.fromkeys(graph, 0.0)
        paths[source] = 1.0
        distance = dict.fromkeys(graph, -1)
        distance[source] = 0
        queue: deque[str] = deque([source])
        while queue:
            vertex = queue.popleft()
            stack.append(vertex)
            for neighbor in graph[vertex]:
                if distance[neighbor] < 0:
                    queue.append(neighbor)
                    distance[neighbor] = distance[vertex] + 1
                if distance[neighbor] == distance[vertex] + 1:
                    paths[neighbor] += paths[vertex]
                    predecessors[neighbor].append(vertex)
        dependency = dict.fromkeys(graph, 0.0)
        while stack:
            child = stack.pop()
            for parent in predecessors[child]:
                dependency[parent] += (paths[parent] / paths[child]) * (1.0 + dependency[child])
            if child != source:
                centrality[child] += dependency[child]
    scale = 1.0 / ((len(graph) - 1) * (len(graph) - 2)) if len(graph) > 2 else 1.0
    return {node: value * scale for node, value in centrality.items()}


def interface_hubs(edges: Iterable[Edge], quantile: float = 0.9) -> set[str]:
    if not 0 < quantile < 1:
        raise ValueError("quantile must lie in (0, 1)")
    degree = degree_centrality(edges)
    if not degree:
        return set()
    ordered = sorted(degree.values())
    threshold = ordered[min(len(ordered) - 1, int(quantile * len(ordered)))]
    return {node for node, value in degree.items() if value >= threshold}
