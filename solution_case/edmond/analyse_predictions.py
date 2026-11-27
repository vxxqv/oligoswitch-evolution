"""Audit published AlphaFold models and their stored residue confidence."""

from collections import Counter, defaultdict
import csv
import hashlib
import itertools
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parents[1]/'dependencies'))
import numpy as np
import networkx as nx
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser

AA=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
            'ARNDCQEGHILKMFPSTWYV'))
CUTOFF=5.0
MINIMUM_RESIDUE_PAIRS=3


def write(name,rows):
    with (ROOT/name).open('w',encoding='utf-8',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def parse(path):
    atoms={};records=Counter();in_model=False;models=0
    for line in path.read_text().splitlines():
        record=line[:6].strip();records[record]+=1
        if record=='MODEL':
            models+=1
            if models>1:break
            in_model=True
        if record=='ENDMDL' and in_model:break
        if record!='ATOM':continue
        residue=line[17:20].strip()
        if residue not in AA:raise ValueError(f'Unexpected ATOM residue: {residue}')
        element=line[76:78].strip() or line[12:16].strip().lstrip('0123456789')[0]
        if element.upper() in {'H','D'}:continue
        chain=line[21];number=int(line[22:26]);insertion=line[26].strip();atom=line[12:16].strip()
        alternate=line[16];occupancy=float(line[54:60]);key=(chain,number,insertion,atom)
        rank=(occupancy,alternate==' ',alternate=='A')
        row={'chain':chain,'number':number,'insertion':insertion,'atom':atom,'residue':residue,
             'confidence':float(line[60:66]),'xyz':[float(line[30:38]),float(line[38:46]),float(line[46:54])],
             'rank':rank}
        if key not in atoms or rank>atoms[key]['rank']:atoms[key]=row
    if records['HETATM']:raise ValueError('Unexpected HETATM record in deposited prediction')
    chains=defaultdict(list)
    for row in atoms.values():chains[row['chain']].append(row)
    residues={};prepared={}
    for chain,rows in chains.items():
        group=defaultdict(list)
        for row in rows:group[(row['number'],row['insertion'])].append(row)
        keys=sorted(group)
        index={key:i for i,key in enumerate(keys)}
        sequence=''
        for key in keys:
            values=group[key];ca=[row for row in values if row['atom']=='CA']
            assert len(ca)==1
            confidence=[row['confidence'] for row in values]
            assert min(confidence)>=0 and max(confidence)<=100
            assert max(confidence)-min(confidence)<1e-9
            sequence+=AA[ca[0]['residue']]
            residues[(chain,index[key])]={'chain':chain,'residue_number':key[0],'insertion_code':key[1],
                                         'amino_acid':AA[ca[0]['residue']],'plddt':ca[0]['confidence']}
        prepared[chain]={'coordinates':np.array([row['xyz'] for row in rows]),
                         'residue_indices':np.array([index[(row['number'],row['insertion'])] for row in rows]),
                         'sequence':sequence,'residues':len(keys)}
    return prepared,residues,dict(records)


def contacts(a,b):
    neighbours=cKDTree(a['coordinates']).query_ball_tree(cKDTree(b['coordinates']),CUTOFF)
    return {(int(a['residue_indices'][i]),int(b['residue_indices'][j]))
            for i,indices in enumerate(neighbours) for j in indices}


def independent_contacts(a,b):
    pairs=set()
    for start in range(0,len(a['coordinates']),256):
        distances=cdist(a['coordinates'][start:start+256],b['coordinates'])
        left,right=np.where(distances<=CUTOFF)
        pairs.update(zip(map(int,a['residue_indices'][start+left]),map(int,b['residue_indices'][right])))
    return pairs


def summarize(values):
    values=np.asarray(values)
    return {'residues':len(values),'mean_plddt':float(np.mean(values)) if len(values) else None,
            'median_plddt':float(np.median(values)) if len(values) else None,
            'minimum_plddt':float(np.min(values)) if len(values) else None,
            'fraction_below_50':float(np.mean(values<50)) if len(values) else None,
            'fraction_below_70':float(np.mean(values<70)) if len(values) else None,
            'fraction_at_least_90':float(np.mean(values>=90)) if len(values) else None}


def main():
    metadata=json.loads((ROOT.parent/'edmond_metadata.json').read_text(encoding='utf-8-sig'))
    sources=[entry['dataFile'] for entry in metadata['data']['latestVersion']['files']
             if entry['dataFile']['filename'].startswith('AlphafoldMultimer') and entry['dataFile']['filename'].endswith('.pdb')]
    constructs=json.loads((ROOT.parent/'source_constructs.json').read_text())
    models=[];chain_rows=[];residue_rows=[];edge_rows=[];regions=[];checks=[];manifest=[]
    for source in sources:
        name=source['filename'];path=ROOT/'raw'/name;raw=path.read_bytes()
        assert len(raw)==source['filesize']
        assert hashlib.md5(raw).hexdigest()==source['checksum']['value'].lower().zfill(32)
        receipt=json.loads((ROOT/'receipts'/f"{source['id']}.json").read_text(encoding='utf-8-sig'))
        assert hashlib.sha256(raw).hexdigest()==receipt['sha256']
        manifest.append(receipt)
        chains,residues,records=parse(path)
        bio=PDBParser(QUIET=True).get_structure(name,path)[0]
        assert len(list(bio.get_chains()))==len(chains)
        for chain in bio:
            sequence=''.join(AA[residue.resname] for residue in chain if 'CA' in residue)
            assert sequence==chains[chain.id]['sequence']
            for idx,residue in enumerate(chain):
                assert abs(residue['CA'].bfactor-residues[(chain.id,idx)]['plddt'])<1e-9
        graph=nx.Graph();graph.add_nodes_from(chains);interface=set()
        for pair_index,(left,right) in enumerate(itertools.combinations(chains,2)):
            pairs=contacts(chains[left],chains[right]);edge=len(pairs)>=MINIMUM_RESIDUE_PAIRS
            if pair_index==0:
                direct=independent_contacts(chains[left],chains[right])
                assert pairs==direct
                shifted={key:value for key,value in chains[left].items()}
                shifted_b={key:value for key,value in chains[right].items()}
                shift=np.array([19.,-31.,7.]);rotation=np.array([[0,1,0],[-1,0,0],[0,0,1]])
                shifted['coordinates']=chains[left]['coordinates']@rotation+shift
                shifted_b['coordinates']=chains[right]['coordinates']@rotation+shift
                assert contacts(shifted,shifted_b)==pairs
                checks.append({'file':name,'parser_sequence_and_confidence_agreement':True,
                               'checked_pair':left+':'+right,'direct_distance_pair_count':len(direct),
                               'tree_search_agrees_with_blockwise_direct_distances':True,
                               'contact_set_invariant_to_common_rigid_transform':True})
            if edge:
                graph.add_edge(left,right)
                interface.update((left,i) for i,j in pairs)
                interface.update((right,j) for i,j in pairs)
            edge_rows.append({'source_filename':name,'chain_1':left,'chain_2':right,
                              'distinct_residue_pair_contacts':len(pairs),'edge_retained':edge,
                              'cutoff_angstrom':CUTOFF,'minimum_residue_pairs':MINIMUM_RESIDUE_PAIRS})
        for key,row in residues.items():
            residue_rows.append({'source_filename':name,**row,'contact_interface':key in interface})
        for chain,data in chains.items():
            sequence=data['sequence']
            matches=[entry['source_label'] for entry in constructs if entry['sequence']==sequence]
            tagged=[entry['source_label'] for entry in constructs if entry['sequence']+'LEHHHHHH'==sequence]
            values=[row['plddt'] for key,row in residues.items() if key[0]==chain]
            chain_rows.append({'source_filename':name,'chain':chain,'sequence':sequence,
                               'exact_untagged_sequence_matches':';'.join(matches),
                               'exact_tagged_sequence_matches':';'.join(tagged),
                               'contact_interface_residues':sum(key[0]==chain for key in interface),**summarize(values)})
        for region in ['all','contact_interface','noninterface']:
            values=[row['plddt'] for key,row in residues.items()
                    if region=='all' or ((key in interface)==(region=='contact_interface'))]
            regions.append({'source_filename':name,'region':region,**summarize(values)})
        models.append({'source_filename':name,'file_id':source['id'],'bytes':len(raw),'sha256':receipt['sha256'],
                       'chains':len(chains),'chain_labels':';'.join(chains),
                       'chain_lengths':';'.join(str(data['residues']) for data in chains.values()),
                       'unique_chain_sequences':len(set(data['sequence'] for data in chains.values())),
                       'heavy_atoms':sum(len(data['coordinates']) for data in chains.values()),
                       'contact_edges':graph.number_of_edges(),'connected_components':nx.number_connected_components(graph),
                       'interface_residues':len(interface),**summarize([row['plddt'] for row in residues.values()]),
                       'records':json.dumps(records,sort_keys=True)})
    write('prediction_model_summary.csv',models)
    write('prediction_chain_summary.csv',chain_rows)
    write('prediction_residue_confidence.csv',residue_rows)
    write('prediction_contact_edges.csv',edge_rows)
    write('prediction_confidence_by_region.csv',regions)
    payload={'source':'published predictions from Sendker et al.; no new AlphaFold execution',
             'model_files':len(models),'bytes':sum(row['bytes'] for row in models),
             'chains':sum(row['chains'] for row in models),'residues':len(residue_rows),
             'contact_cutoff_angstrom':CUTOFF,'minimum_distinct_residue_pairs':MINIMUM_RESIDUE_PAIRS,
             'independent_checks':checks,
             'limitations':'Per-residue pLDDT is local confidence, not independent support for oligomeric state. No PAE, ipTM, model ranking or alternative stoichiometry comparisons are supplied in these PDBs. Residues and chains are not biological replicates.'}
    (ROOT/'prediction_verification_results.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
    (ROOT/'prediction_download_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print(json.dumps(payload,indent=2))


if __name__=='__main__':main()
