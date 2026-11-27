from pathlib import Path
import json
import math

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'validation/root_math'
independent = json.loads((INPUT / 'independent_results.json').read_text())
continuum = json.loads((INPUT / 'continuum_results.json').read_text())
inputs = json.loads((INPUT / 'input_checks.json').read_text())
assert inputs and all(value is True for value in inputs.values())
assert independent['same_source_throughout_run']
assert continuum['source_sha256_at_start'] == continuum['source_sha256_at_end']
errors = independent['checks']['nonuniform_reversible_model']['maximum_absolute_errors']
for value in errors.values():
    assert math.isfinite(value) and abs(value) < 1e-8
analytic = independent['checks']['equal_rate_fast_path']
for row in analytic:
    for name in ['transition_max_error', 'quadrature_max_error', 'block_max_error']:
        if row[name] is not None:
            assert math.isfinite(row[name]) and abs(row[name]) < 1e-8
    assert row['minimum_jump_numerator'] >= -1e-10
for row in independent['robustness']:
    if row['name'] == 'impossible_zero_length_bridge_expected_rejection':
        assert row.get('exception') == 'ValueError'
        continue
    assert 'exception' not in row and not row.get('warnings')
    for key, value in row['result'].items():
        if key.endswith('_error'):
            assert math.isfinite(value) and abs(value) < 1e-8
for row in continuum['finite_cases']:
    for name in ['production_minimum_error', 'production_maximum_error', 'stationary_residual_max']:
        assert math.isfinite(row[name]) and abs(row[name]) < 1e-8
    assert abs(row['max_derivative_finite_difference_error']) < 1e-6
for row in continuum['randomized_dense_enclosure']:
    assert max(row['minimum_grid_escape'], row['maximum_grid_escape']) < 1e-8
report = {'passed': True, 'independent_model_error_maximum': max(map(abs, errors.values())),
          'analytic_cases': len(analytic), 'continuum_finite_cases': len(continuum['finite_cases']),
          'randomized_enclosure_cases': len(continuum['randomized_dense_enclosure']),
          'absolute_tolerance': 1e-8, 'finite_difference_tolerance': 1e-6,
          'maximum_dense_grid_escape': max(max(r['minimum_grid_escape'], r['maximum_grid_escape'])
                                           for r in continuum['randomized_dense_enclosure'])}
(ROOT / 'checks/numeric_receipt.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
print(json.dumps(report))
