"""Diagnose finite-sample MC variance when hidden jumps are rare."""

import csv
import hashlib
import json
import math

import simulation_validation as sim

np = sim.np
HERE = sim.HERE


def moments(tree, root, leaves, observations, k, rate, h):
    base = sim.independent_log_likelihoods(tree, root, leaves, observations, k, rate)
    total_length = sum(data['length'] for _, _, data in tree.edges(data=True))
    values = {}
    for multiplier in (-2, -1, 1, 2):
        s = multiplier * h
        values[multiplier] = rate * total_length * math.expm1(s) + sim.independent_log_likelihoods(
            tree, root, leaves, observations, k, rate * math.exp(s)) - base
    mean = (values[-2] - 8 * values[-1] + 8 * values[1] - values[2]) / (12 * h)
    variance = (-values[2] + 16 * values[1] + 16 * values[-1] - values[-2]) / (12 * h * h)
    return mean, variance


def main():
    original_bytes = (HERE / 'simulation_results.json').read_bytes()
    with (HERE / 'simulation_replicates.csv').open(encoding='utf-8', newline='') as handle:
        records = [row for row in csv.DictReader(handle) if row['observation'] == 'exact']
    index = {(row['setting'], float(row['rate']), int(row['replicate'])): row for row in records}
    rng = np.random.default_rng(sim.SEED)
    summaries = []
    moment_rows = []
    max_mean_error = max_mean_convergence = max_variance_convergence = 0.
    for k in (2, 3, 5):
        for n_leaves in (6, 12):
            tree, root = sim.random_binary_tree(n_leaves, rng)
            leaves = list(range(n_leaves))
            setting = f'k{k}_n{n_leaves}'
            for rate in sim.RATES:
                observations = []
                selected = []
                predicted = []
                realized = []
                hidden = []
                for replicate in range(sim.REPLICATES):
                    state, counts, endpoints = sim.simulate(tree, root, k, rate, rng)
                    exact = np.array([state[node] for node in leaves])
                    for value in exact:
                        if rng.random() > .8:
                            rng.integers(k - 1)
                    row = index[setting, rate, replicate]
                    assert int(row['realized_gains']) == counts[0]
                    assert int(row['realized_losses']) == counts[1]
                    variable = len(set(exact)) > 1
                    assert (row['variable_tips'] == 'True') == variable
                    observations.append(exact)
                    selected.append(variable)
                    predicted.append(float(row['total']))
                    realized.append(int(counts.sum()))
                    hidden.append(int(counts.sum() - endpoints.sum()))
                observations = np.asarray(observations)
                selected = np.asarray(selected)
                predicted = np.asarray(predicted)
                realized = np.asarray(realized)
                hidden = np.asarray(hidden)
                mean1, variance1 = moments(tree, root, leaves, observations, k, rate, .01)
                mean2, variance2 = moments(tree, root, leaves, observations, k, rate, .005)
                assert variance2.min() > -1e-7
                variance2 = np.maximum(variance2, 0)
                max_mean_error = max(max_mean_error, float(np.max(np.abs(mean2 - predicted))))
                max_mean_convergence = max(max_mean_convergence, float(np.max(np.abs(mean1 - mean2))))
                max_variance_convergence = max(max_variance_convergence, float(np.max(np.abs(variance1 - variance2))))
                for replicate in range(sim.REPLICATES):
                    moment_rows.append({'setting': setting, 'rate': rate, 'replicate': replicate,
                                        'variable_tips': bool(selected[replicate]),
                                        'expected_total': float(predicted[replicate]),
                                        'independent_expected_total': float(mean2[replicate]),
                                        'conditional_total_variance': float(variance2[replicate]),
                                        'realized_total': int(realized[replicate]),
                                        'jumps_above_endpoint_changes': int(hidden[replicate])})
                for subset, mask in [('all', np.ones(sim.REPLICATES, bool)), ('variable_tips', selected)]:
                    residual = predicted[mask] - realized[mask]
                    n = int(mask.sum())
                    conditional_se = float(np.sqrt(variance2[mask].sum()) / n)
                    empirical_se = float(residual.std(ddof=1) / math.sqrt(n))
                    summaries.append({'setting': setting, 'rate': rate, 'subset': subset, 'n': n,
                                      'mean_error': float(residual.mean()), 'empirical_standard_error': empirical_se,
                                      'conditional_standard_error': conditional_se,
                                      'empirical_standardized_error': float(residual.mean() / empirical_se),
                                      'conditional_standardized_error': float(residual.mean() / conditional_se),
                                      'realized_histories_with_extra_jumps': int((hidden[mask] > 0).sum()),
                                      'realized_extra_jumps_total': int(hidden[mask].sum())})
    sim.write_csv(HERE / 'simulation_conditional_variance.csv', summaries)
    sim.write_csv(HERE / 'simulation_count_moments.csv', moment_rows)
    payload = {'seed': sim.SEED, 'reconstructed_and_verified_histories': len(moment_rows),
               'original_simulation_results_sha256': hashlib.sha256(original_bytes).hexdigest(),
               'original_results_unchanged': original_bytes == (HERE / 'simulation_results.json').read_bytes(),
               'maximum_independent_conditional_mean_error': max_mean_error,
               'maximum_mean_step_convergence_difference': max_mean_convergence,
               'maximum_variance_step_convergence_difference': max_variance_convergence,
               'maximum_empirical_standardized_error': max(abs(row['empirical_standardized_error']) for row in summaries),
               'maximum_conditional_standardized_error': max(abs(row['conditional_standardized_error']) for row in summaries),
               'triggered_cells': [row for row in summaries if abs(row['empirical_standardized_error']) > 4],
               'interpretation': 'Rare hidden events make within-cell empirical standard errors unreliable at240replicates. The independent conditional-variance identity diagnoses this; the initial trigger is preserved, and normal tail probabilities are not asserted.'}
    (HERE / 'rare_jump_investigation.json').write_text(json.dumps(payload, indent=2), encoding='utf-8')
    print(json.dumps(payload, indent=2))


if __name__ == '__main__':
    main()
