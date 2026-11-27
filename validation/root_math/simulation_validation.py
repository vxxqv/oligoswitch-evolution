"""Independent ER histories, jump calibration, and ascertainment experiment."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
EXPANSION = HERE.parents[1]
sys.path[:0] = [str(EXPANSION / 'dependencies'), str(EXPANSION / 'math')]

import networkx as nx
import numpy as np
from scipy.optimize import minimize_scalar

from root_sensitivity import ReversibleTreeModel, equal_rates


SEED = 2026112703
REPLICATES = 240
RATES = (0.05, 0.5, 3.0)
GRID = np.geomspace(0.001, 30.0, 151)
BOOTSTRAPS = 200


def random_binary_tree(leaves, rng):
    tree = nx.Graph()
    tree.add_nodes_from(range(leaves))
    active = list(range(leaves))
    counter = leaves
    while len(active) > 1:
        chosen = rng.choice(len(active), 2, replace=False)
        children = [active[int(i)] for i in chosen]
        active = [node for i, node in enumerate(active) if i not in chosen]
        for child in children:
            tree.add_edge(counter, child, length=float(rng.gamma(1.2, .2)))
        active.append(counter)
        counter += 1
    total = sum(d['length'] for _, _, d in tree.edges(data=True))
    for _, _, data in tree.edges(data=True):
        data['length'] *= 5.0 / total
    return tree, active[0]


def simulate(tree, root, k, rate, rng):
    state = {root: int(rng.integers(k))}
    counts = np.zeros(2, dtype=int)
    endpoint = np.zeros(2, dtype=int)
    for parent, child in nx.bfs_edges(tree, root):
        current = state[parent]
        jumps = int(rng.poisson(rate * tree[parent][child]['length']))
        for _ in range(jumps):
            new = int(rng.integers(k - 1))
            new += new >= current
            counts[int(new < current)] += 1
            current = new
        state[child] = current
        endpoint[0] += current > state[parent]
        endpoint[1] += current < state[parent]
    return state, counts, endpoint


def independent_log_likelihoods(tree, root, leaves, observations, k, rate):
    """Batch pruning uses closed-form transition entries and explicit scaling."""
    observations = np.asarray(observations)
    n = len(observations)
    children = {node: [] for node in tree}
    traversal = [root]
    for a, b in nx.bfs_edges(tree, root):
        children[a].append(b)
        traversal.append(b)
    likelihood = {}
    scale = {}
    leaf_columns = {node: i for i, node in enumerate(leaves)}
    for node in reversed(traversal):
        if node in leaf_columns:
            value = np.eye(k)[observations[:, leaf_columns[node]]]
        else:
            value = np.ones((n, k))
        normalizer = np.zeros(n)
        for child in children[node]:
            elapsed = rate * k / (k - 1) * tree[node][child]['length']
            decay = math.exp(-elapsed)
            mixed = decay * likelihood[child] + (-math.expm1(-elapsed) / k) * likelihood[child].sum(axis=1, keepdims=True)
            value *= mixed
            normalizer += scale[child]
            maximum = value.max(axis=1)
            value /= maximum[:, None]
            normalizer += np.log(maximum)
        likelihood[node] = value
        scale[node] = normalizer
    return np.log(likelihood[root].mean(axis=1)) + scale[root]


def variable_probability(tree, root, leaves, k, rate):
    constants = np.tile(np.arange(k)[:, None], (1, len(leaves)))
    probability = np.exp(independent_log_likelihoods(tree, root, leaves, constants, k, rate)).sum()
    return max(np.finfo(float).tiny, -math.expm1(math.log(min(probability, 1.0))))


def summarize_residual(rows, field, selection=None):
    values = [row[field] - row['realized_' + field] for row in rows if selection is None or row[selection]]
    array = np.asarray(values, float)
    if not len(array):
        return {'n': 0}
    mean = float(array.mean())
    se = float(array.std(ddof=1) / np.sqrt(len(array))) if len(array) > 1 else None
    return {'n': len(array), 'mean_error': mean, 'monte_carlo_standard_error': se,
            'standardized_error': mean / se if se and se > 0 else 0.0,
            'rmse': float(np.sqrt(np.mean(array ** 2)))}


def write_csv(path, rows):
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    started = time.time()
    source = EXPANSION / 'math/root_sensitivity.py'
    source_hash = hashlib.sha256(source.read_bytes()).hexdigest()
    rng = np.random.default_rng(SEED)
    rows = []
    calibration = []
    settings = []
    tables = {}
    likelihood_discrepancies = []
    for k in (2, 3, 5):
        for n_leaves in (6, 12):
            tree, root = random_binary_tree(n_leaves, rng)
            leaves = list(range(n_leaves))
            setting = f'k{k}_n{n_leaves}'
            settings.append({'setting': setting, 'states': k, 'leaves': leaves, 'root': root,
                             'edges': [[u, v, d['length']] for u, v, d in tree.edges(data=True)]})
            for rate in RATES:
                q, pi = equal_rates(k, rate)
                observed_exact = []
                condition_rows = []
                for replicate in range(REPLICATES):
                    state, counts, endpoints = simulate(tree, root, k, rate, rng)
                    exact = np.array([state[node] for node in leaves])
                    observed_exact.append(exact)
                    for mode, reliability in (('exact', 1.0), ('noisy_known_channel', .8)):
                        if mode == 'exact':
                            observed = exact.copy()
                        else:
                            observed = exact.copy()
                            for j, value in enumerate(observed):
                                if rng.random() > reliability:
                                    wrong = int(rng.integers(k - 1))
                                    observed[j] = wrong + (wrong >= value)
                        emission = {node: np.full(k, (1 - reliability) / (k - 1)) for node in leaves}
                        for node, value in zip(leaves, observed):
                            emission[node][value] = reliability
                        model = ReversibleTreeModel(tree, emission, q, pi)
                        vertex = model.counts_by_vertex_root()
                        expected = vertex[root]
                        all_counts = np.array(list(vertex.values()))
                        log_likelihoods = [model.log_likelihood(node) for node in tree]
                        endpoint_expected = sum((model.endpoint_counts(u, v) for u, v in nx.bfs_edges(tree, root)), start=np.zeros(2))
                        minimum = maximum = None
                        if replicate < 12:
                            candidates = model.continuous_root_candidates()
                            signed = [record['gains'] - record['losses'] for record in candidates]
                            minimum, maximum = min(signed), max(signed)
                        row = {'setting': setting, 'states': k, 'leaves': n_leaves, 'rate': rate,
                               'replicate': replicate, 'observation': mode,
                               'variable_tips': bool(len(set(observed)) > 1),
                               'gains': float(expected[0]), 'losses': float(expected[1]),
                               'total': float(expected.sum()), 'realized_gains': int(counts[0]),
                               'realized_losses': int(counts[1]), 'realized_total': int(counts.sum()),
                               'endpoint_gains': float(endpoint_expected[0]), 'endpoint_losses': float(endpoint_expected[1]),
                               'realized_endpoint_gains': int(endpoints[0]), 'realized_endpoint_losses': int(endpoints[1]),
                               'root_log_likelihood_range': max(log_likelihoods) - min(log_likelihoods),
                               'root_total_jump_range': float(np.ptp(all_counts.sum(axis=1))),
                               'vertex_gain_minus_loss_min': float(np.min(all_counts[:, 0] - all_counts[:, 1])),
                               'vertex_gain_minus_loss_max': float(np.max(all_counts[:, 0] - all_counts[:, 1])),
                               'continuum_gain_minus_loss_min': minimum, 'continuum_gain_minus_loss_max': maximum}
                        rows.append(row)
                        condition_rows.append(row)
                        if mode == 'exact' and replicate < 3:
                            direct = independent_log_likelihoods(tree, root, leaves, observed[None, :], k, rate)[0]
                            likelihood_discrepancies.append(abs(direct - model.log_likelihood(root)))
                for mode in ('exact', 'noisy_known_channel'):
                    mode_rows = [row for row in condition_rows if row['observation'] == mode]
                    for subset in ('all', 'variable_tips'):
                        for field in ('gains', 'losses', 'total', 'endpoint_gains', 'endpoint_losses'):
                            calibration.append({'setting': setting, 'rate': rate, 'observation': mode,
                                                'subset': subset, 'target': field,
                                                **summarize_residual(mode_rows, field, None if subset == 'all' else subset)})
                observations = np.asarray(observed_exact)
                varying = np.ptp(observations, axis=1) > 0
                ll_table = np.array([independent_log_likelihoods(tree, root, leaves, observations, k, r) for r in GRID])
                log_variable = np.log([variable_probability(tree, root, leaves, k, r) for r in GRID])
                tables[setting, rate] = {'tree': tree, 'root': root, 'leaves': leaves, 'k': k,
                                         'observations': observations, 'variable': varying,
                                         'll': ll_table, 'log_variable': log_variable}
                print(json.dumps({'completed': setting, 'rate': rate, 'replicates': REPLICATES,
                                  'variable_exact': int(varying.sum()), 'elapsed_seconds': round(time.time() - started, 1)}), flush=True)

    fit_rows = []
    plateau_rows = []
    bootstrap_rows = []
    for rate in RATES:
        selected_tables = [table for (setting, r), table in tables.items() if r == rate]
        for method in ('all', 'variable_naive', 'variable_conditioned'):
            profiles = []
            count = 0
            for table in selected_tables:
                mask = np.ones(REPLICATES, dtype=bool) if method == 'all' else table['variable']
                likelihoods = table['ll'][:, mask].copy()
                if method == 'variable_conditioned':
                    likelihoods -= table['log_variable'][:, None]
                profiles.append(likelihoods)
                count += int(mask.sum())
            profile = sum((values.sum(axis=1) for values in profiles), start=np.zeros(len(GRID)))
            def objective(log_rate):
                r = math.exp(log_rate)
                total = 0.
                for table in selected_tables:
                    mask = np.ones(REPLICATES, dtype=bool) if method == 'all' else table['variable']
                    total += independent_log_likelihoods(table['tree'], table['root'], table['leaves'], table['observations'][mask], table['k'], r).sum()
                    if method == 'variable_conditioned':
                        total -= mask.sum() * math.log(variable_probability(table['tree'], table['root'], table['leaves'], table['k'], r))
                return -total
            optimum = minimize_scalar(objective, bounds=(math.log(GRID[0]), math.log(GRID[-1])), method='bounded', options={'xatol': 1e-8})
            fitted = math.exp(optimum.x)
            estimates = []
            for bootstrap in range(BOOTSTRAPS):
                sample_profile = np.zeros(len(GRID))
                for values in profiles:
                    ids = rng.integers(values.shape[1], size=values.shape[1])
                    sample_profile += values[:, ids].sum(axis=1)
                estimate = float(GRID[np.argmax(sample_profile)])
                estimates.append(estimate)
                bootstrap_rows.append({'rate': rate, 'method': method, 'replicate': bootstrap, 'grid_rate_estimate': estimate})
            fit_rows.append({'true_rate': rate, 'method': method, 'replicates': count,
                             'rate_estimate': fitted, 'ratio_to_true': fitted / rate,
                             'grid_rate_estimate': float(GRID[np.argmax(profile)]),
                             'bootstrap_grid_lower_025': float(np.quantile(estimates, .025)),
                             'bootstrap_grid_upper_975': float(np.quantile(estimates, .975)),
                             'optimization_success': bool(optimum.success)})
        for (setting, r), table in tables.items():
            if r != rate:
                continue
            for replicate in range(REPLICATES):
                for method in ('unconditioned', 'conditioned_on_variable'):
                    if method != 'unconditioned' and not table['variable'][replicate]:
                        continue
                    profile = table['ll'][:, replicate].copy()
                    if method != 'unconditioned':
                        profile -= table['log_variable']
                    best = int(np.argmax(profile))
                    nearly = GRID[profile >= profile.max() - .1]
                    plateau_rows.append({'setting': setting, 'true_rate': rate, 'replicate': replicate,
                                         'variable_tips': bool(table['variable'][replicate]), 'method': method,
                                         'grid_rate_estimate': float(GRID[best]), 'lower_boundary': best == 0,
                                         'upper_boundary': best == len(GRID) - 1,
                                         'within_0_1_logL_low': float(nearly[0]), 'within_0_1_logL_high': float(nearly[-1]),
                                         'within_0_1_logL_fold_range': float(nearly[-1] / nearly[0])})

    write_csv(HERE / 'simulation_replicates.csv', rows)
    write_csv(HERE / 'simulation_calibration.csv', calibration)
    write_csv(HERE / 'simulation_ascertainment.csv', fit_rows)
    write_csv(HERE / 'simulation_plateaus.csv', plateau_rows)
    write_csv(HERE / 'simulation_rate_bootstrap.csv', bootstrap_rows)
    (HERE / 'simulation_trees.json').write_text(json.dumps(settings, indent=2), encoding='utf-8')
    np.savez_compressed(HERE / 'simulation_likelihood_profiles.npz', rates=GRID,
                        **{f'{s}_rate{r:g}': table['ll'] for (s, r), table in tables.items()})
    summaries = []
    for mode in ('exact', 'noisy_known_channel'):
        for subset in ('all', 'variable_tips'):
            for field in ('gains', 'losses', 'total'):
                summaries.append({'observation': mode, 'subset': subset, 'target': field,
                                  **summarize_residual([row for row in rows if row['observation'] == mode], field,
                                                       None if subset == 'all' else subset)})
    payload = {'seed': SEED, 'replicates_per_setting': REPLICATES, 'conditions': len(tables),
               'latent_histories': len(rows) // 2, 'observation_analyses': len(rows),
               'production_sha256_at_start': source_hash,
               'production_sha256_at_end': hashlib.sha256(source.read_bytes()).hexdigest(),
               'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               'protocol_sha256': hashlib.sha256((HERE / 'simulation_protocol.md').read_bytes()).hexdigest(),
               'maximum_root_log_likelihood_range': max(row['root_log_likelihood_range'] for row in rows),
               'maximum_root_total_jump_range': max(row['root_total_jump_range'] for row in rows),
               'maximum_independent_log_likelihood_difference': max(likelihood_discrepancies),
               'maximum_absolute_cell_standardized_calibration_error': max(abs(row.get('standardized_error', 0)) for row in calibration),
               'pooled_calibration': summaries, 'pooled_rate_fits': fit_rows,
               'elapsed_seconds': time.time() - started,
               'scope': 'Known correct rate/tree/channel calibration plus a separate simulation ascertainment experiment. No empirical evolutionary direction is inferred.'}
    (HERE / 'simulation_results.json').write_text(json.dumps(payload, indent=2), encoding='utf-8')
    print(json.dumps(payload, indent=2), flush=True)


if __name__ == '__main__':
    main()
