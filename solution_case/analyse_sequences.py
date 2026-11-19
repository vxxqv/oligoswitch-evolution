from pathlib import Path
from collections import Counter
import csv
import hashlib
import itertools
import json
import re
import sys

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'dependencies'))
import numpy as np
from Bio import SeqIO

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
inputs={r.id:str(r.seq).upper() for r in SeqIO.parse(ROOT/'extant_cs_proteins.fasta','fasta')}
pattern=re.compile('G[FYAV][GA]H.[IV].{1,2}[RKTQ]..[DV][PS]R')
motifs=[]
for name,sequence in inputs.items():
    matches=list(pattern.finditer(sequence))
    motifs.append({'sequence_id':name,'length':len(sequence),'motif_count':len(matches),
                   'start_positions':';'.join(str(m.start()+1) for m in matches),
                   'catalytic_histidine_positions':';'.join(str(m.start()+4) for m in matches),
                   'matches':';'.join(m.group() for m in matches)})

def save(name,rows):
    with (OUT/name).open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

save('prosite_ps00480.csv',motifs)
alignments={}
validation=[]
position_maps={}
profiles=[]
for method,path in [('MAFFT',ROOT/'cs_mafft_smarts.fasta'),('ClustalOmega',ROOT/'cs_clustalo.fasta')]:
    records={r.id:str(r.seq).upper().replace('.','-') for r in SeqIO.parse(path,'fasta')}
    if set(records)!=set(inputs):
        raise ValueError(f'{method} sequence identities differ from input.')
    if len({len(x) for x in records.values()})!=1:
        raise ValueError('Alignment rows have unequal lengths.')
    for name,sequence in records.items():
        if sequence.replace('-','')!=inputs[name]:
            raise ValueError(f'{method} altered residues in {name}.')
    names=sorted(records)
    array=np.array([list(records[name]) for name in names])
    weights=np.zeros(len(names))
    for column in array.T:
        counts=Counter(x for x in column if x!='-')
        if counts:
            weights+=np.array([0 if x=='-' else 1/(len(counts)*counts[x]) for x in column])
    weights/=weights.sum()
    for i,column in enumerate(array.T):
        valid=column!='-'
        occupancy=weights[valid].sum()
        counts={x:float(weights[column==x].sum()/occupancy) for x in set(column[valid])} if occupancy else {}
        entropy=-sum(p*np.log2(p) for p in counts.values())
        profiles.append({'method':method,'column':i+1,'occupancy':float(valid.mean()),
                         'weighted_occupancy':float(occupancy),'weighted_entropy_bits':float(entropy),
                         'consensus':max(counts,key=counts.get) if counts else '-'})
    mapping={name:np.where(array[i]!='-',np.cumsum(array[i]!='-'),0) for i,name in enumerate(names)}
    position_maps[method]=mapping
    alignments[method]=records
    validation.append({'method':method,'sequences':len(records),'alignment_columns':array.shape[1],
                       'input_residues_preserved':True,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                       'henikoff_weight_effective_n':float(1/np.sum(weights**2))})
comparisons=[]
for a,b in itertools.combinations(sorted(inputs),2):
    sets=[]
    for method in alignments:
        left,right=position_maps[method][a],position_maps[method][b]
        sets.append(set(zip(left[(left>0)&(right>0)],right[(left>0)&(right>0)])))
    union=sets[0]|sets[1]
    comparisons.append({'sequence_a':a,'sequence_b':b,'shared_residue_pairs':len(sets[0]&sets[1]),
                        'union_residue_pairs':len(union),'pair_alignment_jaccard':len(sets[0]&sets[1])/len(union)})
save('alignment_profiles.csv',profiles)
save('alignment_pair_agreement.csv',comparisons)
save('alignment_validation.csv',validation)
receipt={'input_sequences':len(inputs),'motif_positive_sequences':sum(r['motif_count']>0 for r in motifs),
         'pairwise_alignment_comparisons':len(comparisons),
         'median_pair_agreement':float(np.median([r['pair_alignment_jaccard'] for r in comparisons])),
         'minimum_pair_agreement':min(r['pair_alignment_jaccard'] for r in comparisons),
         'pattern_source':'https://prosite.expasy.org/PS00480','pattern_version':2,
         'pattern_info_update':'2024-05-29','retrieved':'2026-11-27','alignments':validation}
(OUT/'sequence_receipt.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt))
