"""Compare all source root placements as unrooted weighted trees."""

from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
sys.path[:0]=[str(BASE/'dependencies'),str(BASE/'math')]
from Bio import Phylo
import numpy as np


def split_weights(tree):
    tips=frozenset(t.name for t in tree.get_terminals())
    weights=defaultdict(float)
    for clade in tree.find_clades():
        if clade is tree.root:continue
        left=frozenset(t.name for t in clade.get_terminals())
        right=tips-left
        key=min((tuple(sorted(left)),tuple(sorted(right))),key=lambda value:(len(value),value))
        weights[key]+=float(clade.branch_length or 0)
    return dict(weights)


def distance_matrix(tree,names):
    return np.array([[tree.distance(a,b) for b in names] for a in names])


def main():
    results_path=BASE/'math/atlas_results/family_results.csv'
    with results_path.open(encoding='utf-8',newline='') as handle:
        records=list(csv.DictReader(handle))
    keys=sorted({(r['family'],r['tree']) for r in records if 'multiple trees' in r.get('reason','')})
    source=BASE/'cohort/atlas_source/code/aln_nLB3'
    output=[]
    for family,suffix in keys:
        directory=source/family
        path=directory/f'mafft-dash.aln.{suffix}.rooted'
        trees=list(Phylo.parse(path,'newick'))
        original=Phylo.read(directory/f'mafft-dash.aln.{suffix}','newick')
        names=sorted(t.name for t in original.get_terminals())
        base_splits=split_weights(original)
        base_distance=distance_matrix(original,names)
        variants=[]
        for index,tree in enumerate(trees):
            same_names=sorted(t.name for t in tree.get_terminals())==names
            weights=split_weights(tree)
            same_splits=set(weights)==set(base_splits)
            lengths=[float(c.branch_length) for c in tree.find_clades() if c is not tree.root]
            root_children=[]
            for child in tree.root.clades:
                root_children.append({'tips':sorted(t.name for t in child.get_terminals()),'length_to_root':child.branch_length})
            variants.append({'record_index':index,'same_tip_names':same_names,'same_unrooted_splits':same_splits,
                             'maximum_split_length_difference':max(abs(weights[key]-base_splits[key]) for key in weights) if same_splits else None,
                             'maximum_tip_distance_difference':float(np.max(np.abs(distance_matrix(tree,names)-base_distance))) if same_names else None,
                             'positive_branch_count':sum(length>0 for length in lengths),'mean_positive_branch':float(np.mean([length for length in lengths if length>0])),
                             'root_children':root_children})
        labels=[int(line.split()[1].split(':')[1]) for line in (directory/(family+'.QS')).read_text().splitlines() if line.strip()]
        coarse=lambda state:state if state<5 else 5
        output.append({'family':family,'tree':suffix,'source_file':path.relative_to(BASE).as_posix(),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                       'rooted_records':len(trees),'tips':len(names),'exact_state_counts':dict(Counter(labels)),
                       'coarse_state_counts':dict(Counter(map(coarse,labels))), 'variants':variants})
    failed=Counter(r['reason'] for r in records if r['status']!='executed' and r['source_error']=='0.0' and r['tree']=='treefile')
    payload={'family_results_sha256':hashlib.sha256(results_path.read_bytes()).hexdigest(),
             'affected_family_tree_files':len(keys),'affected_families':len({f for f,_ in keys}),
             'primary_zero_error_failure_counts':dict(failed),'files':output}
    (HERE/'multiple_roots_audit.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
    print(json.dumps({'affected_family_tree_files':len(keys),'affected_families':len({f for f,_ in keys}),
                      'primary_failures':dict(failed),'files':[{k:v for k,v in row.items() if k not in ['source_file','sha256','variants']} | {'variant_checks':[{k:v for k,v in v.items() if k!='root_children'} for v in row['variants']]} for row in output]},indent=2))


if __name__=='__main__':main()
