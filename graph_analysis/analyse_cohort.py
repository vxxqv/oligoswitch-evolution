from pathlib import Path
import argparse
import csv
import hashlib
import json
import sys

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'dependencies'))
import networkx as nx
import numpy as np
from filtration import graph_at,metrics,connectivity_threshold,filtration_integrals,edge_margin

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'

def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))

def save(path,records):
    with path.open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--manifest',default=str(BASE/'cohort/assembly_manifest.tsv'))
    parser.add_argument('--output',default=str(OUT))
    args=parser.parse_args()
    manifest=Path(args.manifest)
    output=Path(args.output)
    output.mkdir(exist_ok=True)
    primary,sensitivity,integrated=[],[],[]
    for row in rows(manifest):
        directory=BASE/'cohort/derived'/f"{row['pdb_id']}-assembly{row['assembly_id']}"
        nodes=[x['label_chain'] for x in rows(directory/'chains.tsv')]
        table=rows(directory/'interface_births.tsv')
        birthsets={k:{(x['chain_a'],x['chain_b']):float(x[f'birth_k{k}']) if x[f'birth_k{k}'] else np.inf for x in table} for k in [3,5,10,20]}
        reference=graph_at(nodes,birthsets[3],5)
        identity={k:row[k] for k in ['pdb_id','assembly_id','family_id','superfamily_id','canonical_accession']}
        for k,births in birthsets.items():
            threshold,censored=connectivity_threshold(nodes,births)
            integrated.append({**identity,'contact_order':k,'connectivity_threshold':threshold,'right_censored':censored,
                               **filtration_integrals(nodes,births)})
            for radius in [3.5,4,4.5,5,5.5,6,7,8]:
                graph=graph_at(nodes,births,radius)
                sensitivity.append({**identity,'radius':radius,'contact_order':k,**metrics(graph),
                                    'isomorphic_to_primary':nx.is_isomorphic(graph,reference),
                                    'identical_edges_to_primary':set(graph.edges())==set(reference.edges())})
        relevant=[r for r in sensitivity if r['pdb_id']==row['pdb_id'] and r['assembly_id']==row['assembly_id']]
        margin=edge_margin(birthsets[3])
        primary.append({**identity,**metrics(reference),'resolution':row['resolution'],
                        'minimum_observed_coverage':row['minimum_observed_coverage'],
                        'mapped_sequence_mismatches':row['mapped_sequence_mismatches'],
                        'edge_birth_margin':margin,'sufficient_atom_displacement_bound':margin/2,
                        'settings_isomorphic_fraction':float(np.mean([r['isomorphic_to_primary'] for r in relevant])),
                        'settings_identical_fraction':float(np.mean([r['identical_edges_to_primary'] for r in relevant])),
                        'settings_connected_fraction':float(np.mean([r['components']==1 for r in relevant]))})
    save(output/'primary_graphs.csv',primary)
    save(output/'definition_sensitivity.csv',sensitivity)
    save(output/'filtration_integrals.csv',integrated)
    receipt={'assemblies':len(primary),'families':len({r['superfamily_id'] for r in primary}),
             'settings':len(sensitivity),'manifest_sha256':hashlib.sha256(manifest.read_bytes()).hexdigest(),
             'manifest_file':manifest.name,'code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (output/'receipt.json').write_text(json.dumps(receipt,indent=2))
    print(json.dumps(receipt))

if __name__=='__main__':main()
