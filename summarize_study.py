from pathlib import Path
import hashlib
import json
import sys

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE / 'dependencies'))
import numpy as np
import pandas as pd

sources = []


def read(relative, sep=','):
    path = BASE / relative
    sources.append({'path': relative, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
    return pd.read_csv(path, sep=sep)


def describe(values):
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    return dict(zip(['minimum', 'q25', 'median', 'q75', 'maximum'],
                    map(float, np.quantile(x, [0, .25, .5, .75, 1]))))


def family_bootstrap(values, groups, seed=20261127):
    means = pd.Series(np.asarray(values, dtype=float)).groupby(np.asarray(groups)).mean().values
    rng = np.random.default_rng(seed)
    draws = means[rng.integers(0, len(means), size=(10000, len(means)))].mean(axis=1)
    return {'families': len(means), 'mean': float(means.mean()),
            'percentile_95': list(map(float, np.quantile(draws, [.025, .975]))),
            'bootstrap_replicates': 10000, 'seed': seed}


atlas = read('math/atlas_results/family_results.csv')
executed = atlas[atlas.status == 'executed'].copy()
primary = executed[(executed.tree == 'treefile') & (executed.source_error == 0)].copy()
primary['coarse_family'] = primary.family.str.split('.').str[0]
root_summaries = []
for (tree, error), group in executed.groupby(['tree', 'source_error']):
    root_summaries.append({'tree': tree, 'source_error': float(error), 'groups': len(group),
        'direction_reversal': int(group.continuous_direction_reversal.sum()),
        'gain_all_roots': int((group.minimum_continuous_gain_minus_loss > 1e-8).sum()),
        'loss_all_roots': int((group.maximum_continuous_gain_minus_loss < -1e-8).sum()),
        'lower_boundary_supported': int(group.lower_boundary_supported.sum()),
        'upper_boundary_supported': int(group.upper_boundary_supported.sum()),
        'upper_plateau': int(group.upper_plateau.sum())})
conditional = read('math/ascertainment_results/ascertainment_results.csv')
conditional_summaries = []
for error, group in conditional.groupby('source_error'):
    base = executed[(executed.tree == 'treefile') & (executed.source_error == error)]
    merged = group.merge(base[['family', 'exit_rate_per_mean_edge', 'continuous_direction_reversal']], on='family', validate='one_to_one')
    conditional_summaries.append({'source_error': float(error), 'groups': len(group),
        'direction_reversal': int(group.conditional_direction_reversal.sum()),
        'reversal_class_changes': int((merged.conditional_direction_reversal != merged.continuous_direction_reversal).sum()),
        'conditional_rate': describe(group.conditional_exit_rate),
        'rate_ratio_to_unconditional': describe(merged.conditional_exit_rate / merged.exit_rate_per_mean_edge),
        'lower_boundary_supported': int(group.lower_boundary_supported.sum()),
        'upper_boundary_supported': int(group.upper_boundary_supported.sum())})
graphs = read('graph_analysis/results/primary_graphs.csv')
multi = graphs[graphs.subunits > 1]
manifest = read('cohort/assembly_manifest.tsv', '\t')
alternates = read('cohort/assembly_discordance_manifest.tsv', '\t')
summary = {
    'atlas': {'screened_groups': int(atlas.family.nunique()), 'variable_groups': len(primary),
        'monomorphic_groups': int(atlas[atlas.status != 'executed'].family.nunique()),
        'coarse_families': int(primary.coarse_family.nunique()), 'tip_observations': int(primary.tips.sum()),
        'tip_count': describe(primary.tips), 'fits': len(executed), 'root_sensitivity': root_summaries,
        'primary_coarse_family_reversal': family_bootstrap(primary.continuous_direction_reversal, primary.coarse_family),
        'primary_rates': describe(primary.exit_rate_per_mean_edge),
        'primary_expected_jumps': describe(primary.total_jumps),
        'primary_endpoint_change_to_jump_ratio': describe((primary.endpoint_gains + primary.endpoint_losses) / primary.total_jumps),
        'primary_root_likelihood_spread_max': float(primary.root_loglikelihood_spread.max()),
        'primary_total_jump_spread_max': float(primary.total_jump_spread.max()),
        'primary_continuum_grid_difference_max': float(primary.grid_extremum_error.max()),
        'multiple_archived_roots': int((primary.archived_root_records > 1).sum()),
        'ascertainment_fits': len(conditional), 'ascertainment': conditional_summaries},
    'structure': {'assemblies': len(graphs), 'families': int(graphs.superfamily_id.nunique()),
        'multimers': len(multi), 'subunit_counts': {str(int(k)): int(v) for k, v in graphs.subunits.value_counts().sort_index().items()},
        'all_connected': bool((graphs.components == 1).all()),
        'strict_sequence_assemblies': int((graphs.mapped_sequence_mismatches == 0).sum()),
        'settings_isomorphic': describe(multi.settings_isomorphic_fraction),
        'settings_isomorphic_mean': float(multi.settings_isomorphic_fraction.mean()),
        'settings_isomorphic_family_mean': family_bootstrap(multi.settings_isomorphic_fraction, multi.superfamily_id),
        'atom_displacement_bound': describe(multi.sufficient_atom_displacement_bound),
        'same_state_as_source': int(manifest.source_atlas_state_matches_current_assignment.sum()),
        'alternate_assemblies': len(alternates), 'alternate_entries': int(alternates.pdb_id.nunique()),
        'alternate_accessions': int(alternates.canonical_accession.nunique()),
        'alternate_families': int(alternates.superfamily_id.nunique())},
    'sources': sources,
    'bootstrap_interpretation': 'Descriptive family-resampling stability in the selected panel; not a probability sample of all proteins.'
}
out = BASE / 'study_summary.json'
out.write_text(json.dumps(summary, indent=2), encoding='utf-8')
print(json.dumps(summary, indent=2))
