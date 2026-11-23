"""Reproducible summaries of fixed simulation diagnostics."""

import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'dependencies'))
import numpy as np


def read(name):
    with (HERE / name).open(encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle))


def main():
    records = read('simulation_replicates.csv')
    plateaus = read('simulation_plateaus.csv')
    root_rows = []
    for mode in ('exact', 'noisy_known_channel'):
        for rate in (.05, .5, 3.):
            selected = [row for row in records if row['observation'] == mode and float(row['rate']) == rate
                        and row['continuum_gain_minus_loss_min'] != '']
            positive = sum(float(row['continuum_gain_minus_loss_min']) > 1e-8 for row in selected)
            negative = sum(float(row['continuum_gain_minus_loss_max']) < -1e-8 for row in selected)
            root_rows.append({'observation': mode, 'rate': rate, 'diagnostic_replicates': len(selected),
                              'all_root_gain_imbalance': positive, 'all_root_loss_imbalance': negative,
                              'zero_crossing_or_neutral': len(selected) - positive - negative})
    plateau_summary = []
    for rate in (.05, .5, 3.):
        for method in ('unconditioned', 'conditioned_on_variable'):
            for subset in ('all_available', 'variable_tips'):
                selected = [row for row in plateaus if float(row['true_rate']) == rate and row['method'] == method
                            and (subset == 'all_available' or row['variable_tips'] == 'True')]
                plateau_summary.append({'rate': rate, 'method': method, 'subset': subset, 'n': len(selected),
                                         'lower_boundary': sum(row['lower_boundary'] == 'True' for row in selected),
                                         'upper_boundary': sum(row['upper_boundary'] == 'True' for row in selected),
                                         'within_0_1_logL_median_fold_range': float(np.median([float(row['within_0_1_logL_fold_range']) for row in selected])),
                                         'within_0_1_logL_at_least_10_fold': sum(float(row['within_0_1_logL_fold_range']) >= 10 for row in selected)})
    payload = {'continuum_diagnostic_subset': root_rows, 'individual_rate_profiles': plateau_summary,
               'interpretation': 'A root-robust conditional count imbalance can occur under a symmetric generating rate matrix. These fixed diagnostic subsets estimate neither biological prevalence nor false-positive rates for an evolutionary claim.'}
    (HERE / 'simulation_secondary_summary.json').write_text(json.dumps(payload, indent=2), encoding='utf-8')
    print(json.dumps(payload, indent=2))


if __name__ == '__main__':
    main()
