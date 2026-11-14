"""Reversible tree likelihoods and conditional jump counts."""

import math
from decimal import Decimal, localcontext

import networkx as nx
import numpy as np
from scipy.linalg import expm


def equal_rates(k, scale=1.0):
    if k < 2 or scale <= 0:
        raise ValueError('Need at least two states and a positive rate.')
    q = np.full((k, k), scale / (k - 1))
    np.fill_diagonal(q, -scale)
    return q, np.full(k, 1.0 / k)


class ReversibleTreeModel:
    def __init__(self, tree, emissions, q, stationary, order=None):
        if tree.is_directed() or tree.is_multigraph() or not nx.is_tree(tree):
            raise ValueError('Input must be a connected, undirected tree.')
        self.tree = tree.copy()
        self.q = np.array(q, dtype=float, copy=True)
        self.pi = np.array(stationary, dtype=float, copy=True)
        self.k = len(self.pi)
        if self.k < 2:
            raise ValueError('At least two states are required.')
        if self.q.shape != (self.k, self.k):
            raise ValueError('Rate matrix has the wrong shape.')
        if not np.isfinite(self.q).all() or not np.isfinite(self.pi).all():
            raise ValueError('Nonfinite model parameter.')
        if np.any(self.pi <= 0) or not np.isclose(self.pi.sum(), 1):
            raise ValueError('Stationary probabilities must be positive and sum to one.')
        offdiag = self.q.copy()
        np.fill_diagonal(offdiag, 0)
        generator_scale = float(np.max(np.abs(self.q))) or 1.0
        if np.any(offdiag < 0) or not np.allclose((self.q/generator_scale).sum(axis=1), 0, atol=1e-12):
            raise ValueError('Invalid rate matrix.')
        flux = self.pi[:, None] * (self.q/generator_scale)
        if not np.allclose(flux, flux.T, rtol=1e-10, atol=1e-12):
            raise ValueError('The model must satisfy detailed balance.')
        self.order = np.arange(self.k) if order is None else np.array(order, dtype=float, copy=True)
        if len(self.order) != self.k or not np.isfinite(self.order).all() or len(set(self.order)) != self.k:
            raise ValueError('States need a strict order.')
        self.up = np.where(self.order[None, :] > self.order[:, None], offdiag, 0.0)
        self.down = np.where(self.order[None, :] < self.order[:, None], offdiag, 0.0)
        self._transitions = {}
        self._integrals = {}
        self._messages = {}
        self.root_diagnostics = {}
        rates = offdiag[~np.eye(self.k, dtype=bool)]
        self._equal_rate = float(rates[0]) if np.allclose(rates, rates[0], rtol=1e-12, atol=0) else None
        self.emissions = {}
        for node in tree:
            vec = np.array(emissions.get(node, np.ones(self.k)), dtype=float, copy=True)
            if vec.shape != (self.k,) or not np.isfinite(vec).all() or np.any(vec < 0) or vec.sum() <= 0:
                raise ValueError(f'Invalid emission at {node}.')
            self.emissions[node] = vec
        for _, _, data in self.tree.edges(data=True):
            if 'length' not in data:
                raise ValueError('Every branch requires an explicit length.')
            length = float(data['length'])
            if not np.isfinite(length) or length < 0:
                raise ValueError('Branch lengths must be nonnegative.')
            data['length'] = length

    def transition(self, length):
        if length not in self._transitions:
            if self._equal_rate is None:
                matrix = expm(self.q * length)
            else:
                mass = -math.expm1(-self.k * self._equal_rate * length) / self.k
                matrix = np.full((self.k, self.k), mass)
                np.fill_diagonal(matrix, 1 - (self.k - 1) * mass)
            self._transitions[length] = matrix
        return self._transitions[length]

    def integrals(self, length):
        if length in self._integrals:
            return self._integrals[length]
        out = []
        for jump in (self.up, self.down):
            if self._equal_rate is not None and self._equal_rate > 0:
                projection = np.full((self.k, self.k), 1 / self.k)
                residual = np.eye(self.k) - projection
                rate = self.k * self._equal_rate
                decay = math.exp(-rate * length)
                cross = -math.expm1(-rate * length) / rate
                value = (length * projection @ jump @ projection
                         + cross * (projection @ jump @ residual + residual @ jump @ projection)
                         + length * decay * residual @ jump @ residual)
                out.append(value)
                continue
            block = np.zeros((2 * self.k, 2 * self.k))
            block[:self.k, :self.k] = self.q
            block[self.k:, self.k:] = self.q
            block[:self.k, self.k:] = jump
            out.append(expm(block * length)[:self.k, self.k:])
        self._integrals[length] = tuple(out)
        return self._integrals[length]

    def message(self, node, blocked):
        key = (node, blocked)
        stack = [(node, blocked, False)]
        while stack:
            current, parent, ready = stack.pop()
            current_key = (current, parent)
            if current_key in self._messages:
                continue
            children = [child for child in self.tree.neighbors(current) if child != parent]
            if not ready:
                stack.append((current, parent, True))
                stack.extend((child, current, False) for child in children
                             if (child, current) not in self._messages)
                continue
            vec = self.emissions[current].copy()
            norm = float(vec.max())
            vec /= norm
            log_scale = math.log(norm)
            for child in children:
                other, other_scale = self._messages[child, current]
                length = self.tree[current][child]['length']
                vec *= self.transition(length) @ other
                norm = float(vec.max())
                if norm <= 0:
                    raise ValueError('The data have zero probability under this model.')
                vec /= norm
                log_scale += other_scale + math.log(norm)
            self._messages[current_key] = (vec, log_scale)
        return self._messages[key]

    def log_likelihood(self, root=None):
        root = next(iter(self.tree)) if root is None else root
        vec, log_scale = self.message(root, None)
        probability = float(self.pi @ vec)
        return math.log(probability) + log_scale

    def node_posterior(self, node):
        vec, _ = self.message(node, None)
        posterior = self.pi * vec
        return posterior / posterior.sum()

    def edge_counts(self, parent, child):
        left, _ = self.message(parent, child)
        right, _ = self.message(child, parent)
        length = self.tree[parent][child]['length']
        denominator = float((self.pi * left) @ self.transition(length) @ right)
        if denominator <= 0:
            raise ValueError('Zero edge likelihood.')
        return np.asarray([float((self.pi * left) @ integral @ right) / denominator
                           for integral in self.integrals(length)])

    def endpoint_counts(self, parent, child):
        left, _ = self.message(parent, child)
        right, _ = self.message(child, parent)
        length = self.tree[parent][child]['length']
        joint = self.pi[:, None] * left[:, None] * self.transition(length) * right[None, :]
        joint /= joint.sum()
        return np.array([joint[self.order[None, :] > self.order[:, None]].sum(),
                         joint[self.order[None, :] < self.order[:, None]].sum()])

    def counts_by_vertex_root(self):
        root = next(iter(self.tree))
        oriented = list(nx.bfs_edges(self.tree, root))
        counts = {(u, v): self.edge_counts(u, v) for u, v in oriented}
        total = np.sum(list(counts.values()), axis=0) if counts else np.zeros(2)
        by_root = {root: total}
        for parent, child in oriented:
            branch = counts[parent, child]
            by_root[child] = by_root[parent] - branch + branch[::-1]
        return by_root

    def counts_at_edge_root(self, u, v, fraction, vertex_counts=None):
        if not 0 <= fraction <= 1:
            raise ValueError('Root fraction must be in [0, 1].')
        vertex_counts = self.counts_by_vertex_root() if vertex_counts is None else vertex_counts
        length = self.tree[u][v]['length']
        left_t, right_t = fraction * length, (1 - fraction) * length
        mu, _ = self.message(u, v)
        mv, _ = self.message(v, u)
        lu = self.transition(left_t) @ mu
        lv = self.transition(right_t) @ mv
        denominator = float(self.pi @ (lu * lv))
        left = np.array([float((self.pi * lv) @ x @ mu) / denominator
                         for x in self.integrals(left_t)])
        right = np.array([float((self.pi * lu) @ x @ mv) / denominator
                          for x in self.integrals(right_t)])
        return vertex_counts[u] - self.edge_counts(u, v) + left + right

    def declared_root_grid(self, fractions=(0.25, 0.5, 0.75)):
        vertices = self.counts_by_vertex_root()
        rows = [{'kind': 'vertex', 'u': u, 'v': '', 'fraction': 0.0,
                 'gains': float(count[0]), 'losses': float(count[1])}
                for u, count in vertices.items()]
        for u, v in self.tree.edges:
            for fraction in fractions:
                count = self.counts_at_edge_root(u, v, fraction, vertices)
                rows.append({'kind': 'edge', 'u': u, 'v': v, 'fraction': fraction,
                             'gains': float(count[0]), 'losses': float(count[1])})
        return rows

    def stationary_root_fractions(self, u, v):
        if self._equal_rate is None or self._equal_rate <= 0:
            raise ValueError('Continuous root extrema require positive equal rates.')
        length = self.tree[u][v]['length']
        if length == 0:
            return []
        mu, _ = self.message(u, v)
        mv, _ = self.message(v, u)
        rate = self.k * self._equal_rate
        with localcontext() as context:
            context.prec = 60
            context.Emin = -999999999
            context.Emax = 999999999
            left = list(map(Decimal.from_float, mu))
            right = list(map(Decimal.from_float, mv))
            signs = [[int(self.order[j] > self.order[i])-int(self.order[j] < self.order[i])
                      for j in range(self.k)] for i in range(self.k)]
            a_terms = [sum(left)*sum(signs[i][j] for i in range(self.k))*right[j] for j in range(self.k)]
            b_terms = [sum(right)*sum(signs[i])*left[i] for i in range(self.k)]
            a, b = sum(a_terms), sum(b_terms)
            cross = self.k*sum(left[i]*signs[i][j]*right[j] for i in range(self.k) for j in range(self.k))
            c = cross-a-b
            scale = max(sum(map(abs,a_terms)), sum(map(abs,b_terms)), abs(cross), abs(c), Decimal('1e-300'))
            near_cancellation = any(value != 0 and abs(value)/scale < Decimal('1e-12') for value in (a,b,c))
            self.root_diagnostics[u,v] = {'near_cancellation':near_cancellation, 'elapsed_rate':rate*length}
            distance = Decimal.from_float(rate) * Decimal.from_float(length)
            c *= (-distance / 2).exp()
            roots = []
            if a == 0:
                if c != 0:
                    roots = [-b / c]
            else:
                discriminant = c*c - 4*a*b
                if discriminant >= 0:
                    radical = discriminant.sqrt()
                    q = -(c + (radical if c >= 0 else -radical)) / 2
                    if q != 0:
                        roots = [q/a, b/q]
                    elif c == 0:
                        roots = [Decimal(0)]
            fractions = []
            for root in roots:
                if root > 0:
                    fraction = float(Decimal('0.5') + root.ln() / distance)
                    if 0 < fraction < 1 and all(abs(fraction - other) > 1e-13 for other in fractions):
                        fractions.append(fraction)
        return sorted(fractions)

    def continuous_root_candidates(self):
        vertices = self.counts_by_vertex_root()
        rows = [{'kind': 'vertex', 'u': u, 'v': '', 'fraction': 0.0,
                 'gains': float(count[0]), 'losses': float(count[1])}
                for u, count in vertices.items()]
        for u, v in self.tree.edges:
            stationary = self.stationary_root_fractions(u, v)
            for fraction in sorted(set(stationary + [0.25,0.5,0.75])):
                count = self.counts_at_edge_root(u, v, fraction, vertices)
                rows.append({'kind': 'stationary' if fraction in stationary else 'numerical_guard', 'u': u, 'v': v, 'fraction': fraction,
                             'gains': float(count[0]), 'losses': float(count[1])})
        return rows
