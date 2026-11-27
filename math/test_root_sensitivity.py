import itertools
import math

import networkx as nx
import numpy as np

from root_sensitivity import ReversibleTreeModel, equal_rates


def small_model():
    tree = nx.Graph()
    tree.add_edge('r', 'a', length=0.2)
    tree.add_edge('r', 's', length=0.4)
    tree.add_edge('s', 'b', length=0.7)
    tree.add_edge('s', 'c', length=0.3)
    emission = {'a': np.array([0.9, 0.1, 0.0]), 'b': np.array([0.0, 0.2, 0.8]),
                'c': np.array([0.1, 0.7, 0.2])}
    q, pi = equal_rates(3, 0.8)
    return ReversibleTreeModel(tree, emission, q, pi)


def enumerate_likelihood(model, root):
    nodes = list(model.tree)
    total = 0
    post = {node: np.zeros(model.k) for node in nodes}
    for assignment in itertools.product(range(model.k), repeat=len(nodes)):
        states = dict(zip(nodes, assignment))
        probability = model.pi[states[root]]
        for node in nodes:
            probability *= model.emissions[node][states[node]]
        for u, v in nx.bfs_edges(model.tree, root):
            probability *= model.transition(model.tree[u][v]['length'])[states[u], states[v]]
        total += probability
        for node in nodes:
            post[node][states[node]] += probability
    return total, {node: values / total for node, values in post.items()}


def test_exact_enumeration_and_rerooting():
    model = small_model()
    for root in model.tree:
        likelihood, posterior = enumerate_likelihood(model, root)
        np.testing.assert_allclose(model.log_likelihood(root), math.log(likelihood), atol=1e-12)
        for node in model.tree:
            np.testing.assert_allclose(model.node_posterior(node), posterior[node], atol=1e-12)


def test_jump_counts_binary_bridge():
    tree = nx.Graph()
    tree.add_edge(0, 1, length=0.7)
    q, pi = equal_rates(2, 1.3)
    model = ReversibleTreeModel(tree, {0: [1, 0], 1: [0, 1]}, q, pi)
    expected_total = 1.3 * 0.7 / np.tanh(1.3 * 0.7)
    np.testing.assert_allclose(model.edge_counts(0, 1), [(expected_total + 1) / 2, (expected_total - 1) / 2], atol=1e-12)
    np.testing.assert_allclose(model.edge_counts(1, 0), model.edge_counts(0, 1)[::-1], atol=1e-12)
    np.testing.assert_allclose(model.endpoint_counts(0, 1), [1, 0], atol=1e-12)


def test_independent_rate_derivative():
    model = small_model()
    delta = 1e-5
    def log_likelihood(scale):
        q, pi = equal_rates(3, scale)
        return ReversibleTreeModel(model.tree, model.emissions, q, pi).log_likelihood()
    derivative = (log_likelihood(0.8 + delta) - log_likelihood(0.8 - delta)) / (2 * delta)
    expected = 0.8 * derivative + 0.8 * sum(d['length'] for _, _, d in model.tree.edges(data=True))
    for root, values in model.counts_by_vertex_root().items():
        np.testing.assert_allclose(values.sum(), expected, rtol=1e-8)
        direct = sum((model.edge_counts(u, v) for u, v in nx.bfs_edges(model.tree, root)), start=np.zeros(2))
        np.testing.assert_allclose(values, direct, atol=1e-12)


def test_interior_root_against_explicit_split():
    model = small_model()
    for u, v in model.tree.edges:
        for fraction in [0, 0.25, 0.5, 0.75, 1]:
            split = model.tree.copy()
            length = split[u][v]['length']
            split.remove_edge(u, v)
            split.add_edge('new', u, length=length * fraction)
            split.add_edge('new', v, length=length * (1 - fraction))
            other = ReversibleTreeModel(split, model.emissions, model.q, model.pi)
            direct = sum((other.edge_counts(a, b) for a, b in nx.bfs_edges(split, 'new')), start=np.zeros(2))
            np.testing.assert_allclose(model.counts_at_edge_root(u, v, fraction), direct, atol=1e-12)
            np.testing.assert_allclose(other.log_likelihood('new'), model.log_likelihood(), atol=1e-12)


def test_reject_nonreversible_model():
    model = small_model()
    q = np.array([[-2, 2, 0], [0, -2, 2], [2, 0, -2.]])
    try:
        ReversibleTreeModel(model.tree, model.emissions, q, np.full(3, 1 / 3))
    except ValueError as error:
        assert 'detailed balance' in str(error)
    else:
        raise AssertionError('A nonreversible model was accepted.')


def test_scaled_emissions_and_deep_path():
    tree = nx.path_graph(1500)
    nx.set_edge_attributes(tree, 0.4, 'length')
    q, pi = equal_rates(3)
    base = {0: np.array([0.2, 0.3, 0.5]), 1499: np.array([0.7, 0.2, 0.1])}
    original = ReversibleTreeModel(tree, base, q, pi)
    scaled = ReversibleTreeModel(tree, {n: v * 1e-200 for n, v in base.items()}, q, pi)
    np.testing.assert_allclose(scaled.log_likelihood() - original.log_likelihood(), 2 * math.log(1e-200), atol=1e-11)
    np.testing.assert_allclose(scaled.node_posterior(0), original.node_posterior(0), atol=1e-12)
    assert np.isfinite(original.log_likelihood(1499))


def test_continuous_extremum_and_long_branch():
    q, pi = equal_rates(2)
    for length in [2, 100, 400, 1000]:
        tree = nx.Graph()
        tree.add_edge(0, 1, length=length)
        model = ReversibleTreeModel(tree, {0: [0.9, 0.1], 1: [0.6, 0.4]}, q, pi)
        fractions = model.stationary_root_fractions(0, 1)
        assert len(fractions) == 1
        np.testing.assert_allclose(fractions[0], 0.5 + math.log(4)/(4*length), atol=1e-14)
        if length == 2:
            analytic = min(row['gains'] for row in model.continuous_root_candidates())
            grid = min(row['gains'] for row in model.declared_root_grid())
            assert analytic < grid - 0.002


def test_tiny_branch_binary_bridge():
    tree = nx.Graph()
    tree.add_edge(0, 1, length=1e-18)
    q, pi = equal_rates(2)
    model = ReversibleTreeModel(tree, {0: [1, 0], 1: [0, 1]}, q, pi)
    np.testing.assert_allclose(model.edge_counts(0, 1), [1, 0], atol=1e-12)


def test_continuum_encloses_dense_multistate_grid():
    model = small_model()
    candidates = np.array([row['gains'] for row in model.continuous_root_candidates()])
    dense = np.array([row['gains'] for row in model.declared_root_grid(np.linspace(0, 1, 101))])
    assert candidates.min() <= dense.min() + 1e-12
    assert candidates.max() >= dense.max() - 1e-12
