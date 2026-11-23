"""Independent finite-state and quadrature audit of root sensitivity."""

from __future__ import annotations

import hashlib
import importlib.util
import itertools
import json
import math
from pathlib import Path
import sys
import traceback
import warnings

HERE = Path(__file__).resolve().parent
EXPANSION = HERE.parents[1]
sys.path.insert(0, str(EXPANSION / "dependencies"))
sys.path.insert(0, str(EXPANSION / "math"))

import networkx as nx
import numpy as np
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss
from root_sensitivity import ReversibleTreeModel, equal_rates


def reversible_generator(pi, seed):
    rng = np.random.default_rng(seed)
    exchange = np.exp(rng.normal(0, 1.5, (len(pi), len(pi))))
    exchange = (exchange + exchange.T) / 2
    q = exchange * np.asarray(pi)[None, :]
    np.fill_diagonal(q, 0)
    np.fill_diagonal(q, -q.sum(axis=1))
    return q / (-np.asarray(pi) @ np.diag(q))


def quadrature_integral(q, jump, length, points=96):
    nodes, weights = leggauss(points)
    value = np.zeros_like(q)
    for node, weight in zip(nodes, weights):
        t = length * (node + 1) / 2
        value += weight * (expm(q * t) @ jump @ expm(q * (length - t)))
    return value * length / 2


def van_loan(q, jump, length):
    k = len(q)
    block = np.block([[q, jump], [np.zeros_like(q), q]])
    return expm(block * length)[:k, k:]


def enumerate_tree(tree, emissions, q, pi, root):
    nodes = list(tree)
    k = len(pi)
    oriented = list(nx.bfs_edges(tree, root))
    transition = {(a,b):expm(q*tree[a][b]['length']) for a,b in oriented}
    marginals = {node:np.zeros(k) for node in nodes}
    joints = {edge:np.zeros((k,k)) for edge in oriented}
    total = 0.0
    for assignment in itertools.product(range(k), repeat=len(nodes)):
        state = dict(zip(nodes, assignment))
        probability = pi[state[root]]
        for node in nodes:
            probability *= np.asarray(emissions.get(node,np.ones(k)))[state[node]]
        for a,b in oriented:
            probability *= transition[a,b][state[a],state[b]]
        total += probability
        for node in nodes:
            marginals[node][state[node]] += probability
        for a,b in oriented:
            joints[a,b][state[a],state[b]] += probability
    return total, {n:v/total for n,v in marginals.items()}, {e:v/total for e,v in joints.items()}


def expected_from_joint(q, pi, length, joint, order):
    off = q.copy()
    np.fill_diagonal(off,0)
    p = expm(q*length)
    result = []
    for mask in (order[None,:]>order[:,None],order[None,:]<order[:,None]):
        integral = quadrature_integral(q,np.where(mask,off,0),length)
        bridge = np.divide(integral,p,out=np.zeros_like(p),where=p>0)
        result.append(np.sum(joint*bridge))
    return np.array(result)


def record_problem(name, fn):
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            result = fn()
        return {'name':name,'result':result,'warnings':[str(w.message) for w in caught]}
    except Exception as error:
        return {'name':name,'exception':type(error).__name__,'message':str(error)}


def run():
    source = EXPANSION/'math/root_sensitivity.py'
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    output = {'source_sha256_at_start':digest,'checks':{},'robustness':[]}

    spec=importlib.util.spec_from_file_location('original_tests',EXPANSION/'math/test_root_sensitivity.py')
    original=importlib.util.module_from_spec(spec);spec.loader.exec_module(original)
    original_results=[]
    for name in sorted(n for n in vars(original) if n.startswith('test_')):
        original_results.append(record_problem(name,lambda name=name:getattr(original,name)()))
    output['original_tests']=original_results

    # Unlike the original fixtures, this tree uses nonuniform equilibrium,
    # unequal exchangeabilities, internal-node evidence, and a zero branch.
    tree=nx.Graph()
    tree.add_edge('r','a',length=0.0)
    tree.add_edge('r','s',length=0.43)
    tree.add_edge('s','b',length=1.7)
    tree.add_edge('s','c',length=0.012)
    pi=np.array([0.015,0.09,0.295,0.60])
    q=reversible_generator(pi,111)
    emissions={'a':[.92,.04,.03,.01],'b':[.01,.11,.58,.30],
               'c':[.03,.48,.37,.12],'s':[.2,.3,.4,.9]}
    order=np.array([8,1,5,3])
    model=ReversibleTreeModel(tree,emissions,q,pi,order)
    errors={'log_likelihood':[],'posteriors':[],'edge_jump_counts':[],'endpoints':[],
            'vertex_totals':[],'interior_totals':[],'interior_likelihood':[],'reverse_swap':[]}
    for root in tree:
        probability,marginals,joints=enumerate_tree(tree,emissions,q,pi,root)
        errors['log_likelihood'].append(abs(model.log_likelihood(root)-math.log(probability)))
        for node in tree:
            errors['posteriors'].append(float(np.max(np.abs(model.node_posterior(node)-marginals[node]))))
        total=np.zeros(2)
        for (a,b),joint in joints.items():
            expected=expected_from_joint(q,pi,tree[a][b]['length'],joint,order)
            actual=model.edge_counts(a,b)
            errors['edge_jump_counts'].append(float(np.max(np.abs(expected-actual))))
            errors['reverse_swap'].append(float(np.max(np.abs(actual-model.edge_counts(b,a)[::-1]))))
            endpoints=np.array([joint[order[None,:]>order[:,None]].sum(),joint[order[None,:]<order[:,None]].sum()])
            errors['endpoints'].append(float(np.max(np.abs(endpoints-model.endpoint_counts(a,b)))))
            total+=expected
        errors['vertex_totals'].append(float(np.max(np.abs(total-model.counts_by_vertex_root()[root]))))

    fractions=[0.,1e-12,.1,.25,.5,.75,.9,1-1e-12,1.]
    for a,b in tree.edges:
        length=tree[a][b]['length']
        for fraction in fractions:
            split=tree.copy();split.remove_edge(a,b)
            split.add_edge('new',a,length=length*fraction)
            split.add_edge('new',b,length=length*(1-fraction))
            probability,_,joints=enumerate_tree(split,emissions,q,pi,'new')
            total=np.zeros(2)
            for (u,v),joint in joints.items():
                total+=expected_from_joint(q,pi,split[u][v]['length'],joint,order)
            errors['interior_totals'].append(float(np.max(np.abs(total-model.counts_at_edge_root(a,b,fraction)))))
            errors['interior_likelihood'].append(abs(math.log(probability)-model.log_likelihood()))
    output['checks']['nonuniform_reversible_model']={'stationary':pi.tolist(),'order':order.tolist(),
        'maximum_absolute_errors':{k:max(v) for k,v in errors.items()},'interior_roots_checked':len(tree.edges)*len(fractions),
        'declared_default_grid_size':len(model.declared_root_grid()),'expected_default_grid_size':len(tree)+3*len(tree.edges)}

    analytic=[]
    for k in [2,3,5]:
        for scale in [1e-6,.7,9.]:
            for length in [0.,1e-18,1e-10,1e-5,.03,1.,100.]:
                g=nx.Graph();g.add_edge(0,1,length=length)
                eq,ep=equal_rates(k,scale)
                m=ReversibleTreeModel(g,{},eq,ep)
                matrix_error=float(np.max(np.abs(m.transition(length)-expm(eq*length))))
                quadrature_errors=[];block_errors=[];minima=[]
                for actual,jump in zip(m.integrals(length),[m.up,m.down]):
                    # Quadrature is resolved at moderate elapsed rate. The block
                    # exponential remains a separate check of the long-time path.
                    if scale*length <= 10:
                        quadrature_errors.append(float(np.max(np.abs(actual-quadrature_integral(eq,jump,length)))))
                    block_errors.append(float(np.max(np.abs(actual-van_loan(eq,jump,length)))))
                    minima.append(float(actual.min()))
                analytic.append({'states':k,'scale':scale,'length':length,'transition_max_error':matrix_error,
                    'quadrature_max_error':max(quadrature_errors) if quadrature_errors else None,
                    'block_max_error':max(block_errors),'minimum_jump_numerator':min(minima)})
    output['checks']['equal_rate_fast_path']=analytic

    def tiny_bridge(length):
        g=nx.Graph();g.add_edge(0,1,length=length)
        eq,ep=equal_rates(2,1.3)
        m=ReversibleTreeModel(g,{0:[1,0],1:[0,1]},eq,ep)
        actual=m.edge_counts(0,1)
        expected_total=1.3*length/np.tanh(1.3*length)
        expected=np.array([(expected_total+1)/2,(expected_total-1)/2])
        return {'length':length,'counts':actual.tolist(),'expected':expected.tolist(),
                'max_error':float(np.max(np.abs(actual-expected)))}
    for t in [1e-18,1e-14,1e-10,1e-6]:
        output['robustness'].append(record_problem(f'tiny_binary_bridge_{t}',lambda t=t:tiny_bridge(t)))

    def rescaled_emissions(scale):
        g=nx.path_graph(2)
        nx.set_edge_attributes(g,.4,'length')
        eq,ep=equal_rates(3,.7)
        emission={0:np.array([.2,.3,.5]),1:np.array([.7,.2,.1])}
        base=ReversibleTreeModel(g,emission,eq,ep)
        scaled=ReversibleTreeModel(g,{n:v*scale for n,v in emission.items()},eq,ep)
        return {'scale':scale,'log_likelihood_error':abs(scaled.log_likelihood()-base.log_likelihood()-2*math.log(scale)),
                'count_error':float(np.max(np.abs(scaled.counts_by_vertex_root()[0]-base.counts_by_vertex_root()[0])))}
    for scale in [1e-200,1e200]:
        output['robustness'].append(record_problem(f'emission_rescaling_{scale}',lambda scale=scale:rescaled_emissions(scale)))

    def deep_path(n):
        g=nx.path_graph(n);nx.set_edge_attributes(g,.001,'length')
        eq,ep=equal_rates(2,.3)
        m=ReversibleTreeModel(g,{0:[1,0],n-1:[0,1]},eq,ep)
        actual=m.log_likelihood(0)
        expected=math.log(ep[0]*expm(eq*.001*(n-1))[0,1])
        return {'nodes':n,'log_likelihood_error':abs(actual-expected)}
    for n in [250,600,1200]:
        output['robustness'].append(record_problem(f'deep_path_{n}',lambda n=n:deep_path(n)))

    def large_star():
        n=1500;g=nx.star_graph(n);nx.set_edge_attributes(g,.1,'length')
        eq=np.zeros((2,2));ep=np.array([.2,.8])
        m=ReversibleTreeModel(g,{i:[.9,.1] for i in range(1,n+1)},eq,ep)
        expected=np.logaddexp(np.log(ep[0])+n*np.log(.9),np.log(ep[1])+n*np.log(.1))
        actual=m.log_likelihood(0)
        return {'nodes':len(g),'log_likelihood_error':abs(actual-expected),
                'total_jumps':m.counts_by_vertex_root()[0].tolist()}
    output['robustness'].append(record_problem('large_star_zero_rate',large_star))

    def singleton():
        g=nx.Graph();g.add_node('a');eq,ep=equal_rates(3,.2)
        m=ReversibleTreeModel(g,{'a':[.2,.4,.8]},eq,ep)
        return {'log_likelihood':m.log_likelihood(),'expected_log_likelihood':math.log(ep@np.array([.2,.4,.8])),
                'counts':m.counts_by_vertex_root()['a'].tolist(),'root_grid':m.declared_root_grid()}
    output['robustness'].append(record_problem('singleton',singleton))

    def incompatible_zero_length():
        g=nx.Graph();g.add_edge(0,1,length=0.);eq,ep=equal_rates(2,1.)
        return ReversibleTreeModel(g,{0:[1,0],1:[0,1]},eq,ep).log_likelihood()
    output['robustness'].append(record_problem('impossible_zero_length_bridge_expected_rejection',incompatible_zero_length))

    output['source_sha256_at_end']=hashlib.sha256(source.read_bytes()).hexdigest()
    output['same_source_throughout_run']=output['source_sha256_at_end']==digest
    (HERE/'independent_results.json').write_text(json.dumps(output,indent=2),encoding='utf-8')
    print(json.dumps({'source_sha256':digest,'same_source':output['same_source_throughout_run'],
                      'nonuniform_errors':output['checks']['nonuniform_reversible_model'],
                      'analytic_max_transition_error':max(r['transition_max_error'] for r in analytic),
                      'analytic_max_quadrature_error':max(r['quadrature_max_error'] or 0 for r in analytic),
                      'analytic_max_block_error':max(r['block_max_error'] for r in analytic),
                      'robustness':output['robustness']},indent=2))


if __name__=='__main__':
    run()
