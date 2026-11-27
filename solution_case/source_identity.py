from pathlib import Path
import json
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'dependencies'))
from Bio.Seq import Seq
from Bio.SeqUtils import molecular_weight
import openpyxl

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / 'source'
ns = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
with zipfile.ZipFile(SOURCE / '41467_2024_54408_MOESM3_ESM.docx') as archive:
    xml = ET.fromstring(archive.read('word/document.xml'))
rows = []
for tr in xml.findall('.//w:tr', ns):
    cells = [' '.join(''.join(p.itertext()) for p in cell.findall('.//w:t', ns)).strip()
             for cell in tr.findall('./w:tc', ns)]
    if len(cells) != 2:
        continue
    label, raw = cells
    dna = re.sub(r'\s+', '', raw).upper()
    if len(dna) < 90 or set(dna) - set('ACGT'):
        continue
    protein = str(Seq(dna[:len(dna)//3*3]).translate()).rstrip('*')
    rows.append({'source_label': label, 'dna_length': len(dna), 'remainder': len(dna) % 3,
                 'protein_length': len(protein), 'sequence': protein, 'internal_stop': '*' in protein,
                 'untagged_mass_kda': molecular_weight(protein, seq_type='protein') / 1000 if '*' not in protein else None})
(ROOT / 'source_constructs.json').write_text(json.dumps(rows, indent=2), encoding='utf-8')
extant = [r for r in rows if not re.search(r'\banc\b', r['source_label'], re.I)]
valid = [r for r in extant if not r['remainder'] and not r['internal_stop']]
for row in rows:
    if not row['remainder'] and not row['internal_stop']:
        row['tagged_mass_kda'] = molecular_weight(row['sequence'] + 'LEHHHHHH', seq_type='protein') / 1000
    row['extant'] = row in extant
(ROOT / 'source_constructs.json').write_text(json.dumps(rows, indent=2), encoding='utf-8')
(ROOT / 'extant_cs_proteins.fasta').write_text(''.join('>' + re.sub(r'\s+', '_', row['source_label']) + '\n' + row['sequence'] + '\n' for row in valid), encoding='utf-8')
print(json.dumps({'constructs':len(rows), 'invalid_constructs':[{k:v for k,v in r.items() if k != 'sequence'} for r in rows if r['remainder'] or r['internal_stop']]}))
