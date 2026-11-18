from pathlib import Path
from collections import Counter
import csv
import gzip
import hashlib
import json
import re
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'dependencies'))
import numpy as np
import openpyxl
from Bio.SeqUtils import molecular_weight

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
constructs = json.loads((ROOT / 'source_constructs.json').read_text())
def normalize(s):
    return re.sub(r'[^a-z0-9]', '', s.lower())

index = {}
for row in constructs:
    words = row['source_label'].split()
    key = words[0][0] + words[1] if row['extant'] else ''.join(words)
    index[normalize(key)] = row
aliases = {'nopinata':'ninopinata', 'polsenii':'polseni', 'cwoesi':'cwoesei',
           'climnicola':'climicola',
           'crheinhardtii':'creinhardtii', 'mflagellatus':'mflagellates',
           'cyantohece':'csp', 'cyanobium':'csp', 'mad59944':'mbacterium',
           'sandaracinussp':'ssp', 'synechocystis6803':'ssp'}
special_species = {'cyantohece':'Cyanothece', 'cyanobium':'Cyanobium',
                   'sandaracinussp':'Sandaracinus', 'synechocystis6803':'Synechocystis'}
for alias,species in special_species.items():
    index[alias] = next(r for r in constructs if r['source_label'].startswith(species))

def identify(label):
    key = normalize(label)
    if key in special_species:
        return index[key], 'extant', 'baseline'
    if 'delta487513' in key:
        original = index['acomosus']
        row = dict(original)
        row['sequence'] = original['sequence'][:486]
        row['tagged_mass_kda'] = molecular_weight(row['sequence']+'LEHHHHHH', seq_type='protein')/1000
        return row, 'engineered_deletion', 'acetyl_CoA' if 'acetyl' in key else 'baseline'
    if 'acetyl' in key and key.startswith('acomosus'):
        return index['acomosus'], 'extant', 'acetyl_CoA'
    if key in index:
        row = index[key]
        return row, 'extant' if row['extant'] else 'ancestral', 'baseline'
    if 'anc1bsecfraction' in key:
        return index['anc1b'], 'SEC_fraction', 'fractionated'
    if key.startswith('altallanc'):
        return None, 'ancestral_unresolved', 'baseline'
    if re.search(r'[a-z]\d+[a-z]', key) or key.endswith('a5'):
        return None, 'engineered_variant', 'unresolved'
    key = aliases.get(key, key)
    row = index.get(key)
    return row, ('extant' if row['extant'] else 'ancestral') if row else 'unresolved', 'baseline'

records, traces, summaries, bands, particles, seen = [], [], [], [], [], {}
for path in sorted((ROOT/'source_tables').glob('*.xlsx')):
    if path.name.startswith('._'):
        continue
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    for sheet in book:
        iterator = sheet.iter_rows(values_only=True)
        header = next(iterator, ())
        units = next(iterator, ())
        columns = [j for j,unit in enumerate(units) if str(unit).strip()=='masses_kDa']
        if not columns:
            continue
        arrays = {j:[] for j in columns}
        for line in iterator:
            for j in columns:
                value = line[j] if j < len(line) else None
                if isinstance(value,(int,float)) and np.isfinite(value):
                    arrays[j].append(float(value))
        for j,values in arrays.items():
            label = str(header[j])
            row, stratum, condition = identify(label)
            if re.fullmatch(r'F[1-5]', label) and path.name in ['SourceData_S7.xlsx','SourceData_S11.xlsx']:
                row = index['anc3a' if path.name=='SourceData_S7.xlsx' else 'dpimensis']
                stratum,condition = 'SEC_fraction','fractionated'
            masses = np.asarray(values)
            trace_id = f'{path.stem}:{sheet.title}:{j+1}'
            digest = hashlib.sha256(masses.astype('<f8').tobytes()).hexdigest()
            duplicate = seen.get(digest, '')
            seen.setdefault(digest,trace_id)
            valid_sequence = row is not None and not row['remainder'] and not row['internal_stop']
            record = {'trace_id':trace_id, 'workbook':path.name, 'sheet':sheet.title, 'column':j+1,
                      'source_label':label, 'stratum':stratum, 'condition':condition,
                      'construct_label': row['source_label'] if row else '',
                      'sequence_valid':valid_sequence, 'total_numeric_particles':len(masses),
                      'nonpositive_particles':int((masses<=0).sum()), 'particle_sha256':digest,
                      'exact_duplicate_of':duplicate,
                      'tagged_monomer_kda':row.get('tagged_mass_kda') if valid_sequence else None}
            records.append(record)
            for n,mass in enumerate(masses):
                particles.append({'trace_id':trace_id, 'particle_index':n+1, 'mass_kda':float(mass)})
            if not valid_sequence:
                continue
            monomer = row['tagged_mass_kda']
            for tolerance in [0.10,0.15,0.20]:
                states = np.arange(1,25)
                lower = np.maximum(1,np.ceil(masses/(monomer*(1+tolerance))).astype(np.int64))
                upper = np.floor(masses/(monomer*(1-tolerance))).astype(np.int64)
                multiplicity = np.maximum(0,upper-lower+1)
                counts = np.array([((multiplicity==1)&(lower==state)).sum() for state in states])
                summary = {**record, 'relative_tolerance':tolerance,
                           'unique_assignment_count':int((multiplicity==1).sum()),
                           'unique_above_reporting_range':int(((multiplicity==1)&(lower>24)).sum()),
                           'ambiguous_count':int((multiplicity>1).sum()),
                           'unassigned_count':int((multiplicity==0).sum()),
                           'modal_unique_band':int(states[counts.argmax()]) if counts.sum() else None,
                           'bands_at_least_10percent_total':int((counts>=len(masses)*0.10).sum()),
                           'median_mass_kda':float(np.median(masses)),
                           'p05_mass_kda':float(np.quantile(masses,.05)),
                           'p95_mass_kda':float(np.quantile(masses,.95))}
                summaries.append(summary)
                for state,count in zip(states,counts):
                    bands.append({'trace_id':trace_id,'relative_tolerance':tolerance,'mass_multiple':int(state),
                                  'unique_particles':int(count), 'fraction_all_particles':float(count/len(masses)) if len(masses) else None})
    book.close()

def write_csv(path, data):
    if not data:
        return
    with path.open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(data[0])); writer.writeheader(); writer.writerows(data)
write_csv(OUT/'trace_inventory.csv',records)
write_csv(OUT/'assignment_sensitivity.csv',summaries)
write_csv(OUT/'particle_bands.csv',bands)
with gzip.open(OUT/'particles.csv.gz','wt',newline='',encoding='utf-8') as stream:
    writer=csv.DictWriter(stream,fieldnames=list(particles[0])); writer.writeheader(); writer.writerows(particles)
present = {r['construct_label'] for r in records if r['stratum']=='extant'}
coverage = [{'source_label':r['source_label'],'valid_sequence':not r['remainder'] and not r['internal_stop'],
             'workbook_trace_available':r['source_label'] in present} for r in constructs if r['extant']]
write_csv(OUT/'extant_sequence_coverage.csv',coverage)
result={'trace_count':len(records),'particle_count':len(particles),'strata':dict(Counter(r['stratum'] for r in records)),
        'extant_sequences':len(coverage),'extant_sequences_with_trace':sum(r['workbook_trace_available'] for r in coverage),
        'exact_duplicate_traces':sum(bool(r['exact_duplicate_of']) for r in records),
        'unresolved_labels':[r['source_label'] for r in records if r['stratum']=='unresolved']}
(OUT/'receipt.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result))
