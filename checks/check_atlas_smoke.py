from pathlib import Path
import csv
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'math'))
from run_atlas import analyse

with (ROOT / 'math/atlas_results/family_results.csv').open(encoding='utf-8', newline='') as stream:
    rows = list(csv.DictReader(stream))
families = sorted({row['family'] for row in rows if row['status'] == 'executed'})[:2]
results = [analyse((family, 'treefile', error)) for family in families for error in [0.0, 0.15]]
for result in results:
    row = result['summary']
    assert row['status'] == 'executed', row
    assert row['root_loglikelihood_spread'] < 1e-7, row
    assert row['total_jump_spread'] < 1e-7, row
    assert row['minimum_continuous_gain_minus_loss'] <= row['maximum_continuous_gain_minus_loss'], row
report = {'newly_refitted_models': len(results), 'families': families, 'passed': True,
          'results': [result['summary'] for result in results]}
(ROOT / 'checks/atlas_smoke_receipt.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
print(json.dumps({'newly_refitted_models': len(results), 'passed': True}))
