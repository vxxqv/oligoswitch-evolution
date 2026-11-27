"""Targeted regression checks for model-input failures found in review."""

import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[1]/'dependencies'),str(HERE.parents[1]/'math')]
import networkx as nx
import numpy as np
from root_sensitivity import ReversibleTreeModel,equal_rates


def main():
    tree=nx.Graph();tree.add_edge(0,1,length=1e14)
    q,pi=equal_rates(2,1e-14)
    tests={}
    try:
        ReversibleTreeModel(tree,{0:[1,0],1:[0,1]},q,[.9,.1])
        tests['tiny_nonstationary_rejected']=False
    except ValueError as error:
        tests['tiny_nonstationary_rejected']='detailed balance' in str(error)
    q,pi=equal_rates(3,.7)
    tree[0][1]['length']=.5
    emission={0:np.array([.1,.7,.2]),1:np.array([.8,.1,.1])}
    model=ReversibleTreeModel(tree,emission,q,pi)
    original=model.log_likelihood()
    q[:]=0;pi[:]=[1,0,0];emission[0][:]=[0,0,1]
    tests['caller_mutation_does_not_change_model']=model.log_likelihood()==original
    for label,graph in [('directed',nx.DiGraph([(0,1)])),('multigraph',nx.MultiGraph([(0,1)])),('missing_length',nx.path_graph(2))]:
        try:
            eq,ep=equal_rates(2)
            ReversibleTreeModel(graph,{},eq,ep)
            tests[label+'_rejected']=False
        except ValueError:
            tests[label+'_rejected']=True
    assert all(tests.values())
    (HERE/'input_checks.json').write_text(json.dumps(tests,indent=2),encoding='utf-8')
    print(json.dumps(tests,indent=2))


if __name__=='__main__':
    main()
