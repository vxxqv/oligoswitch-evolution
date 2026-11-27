from pathlib import Path
import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'dependencies'))
import networkx as nx
import numpy as np
from Bio import Phylo
from scipy.optimize import minimize_scalar
from root_sensitivity import ReversibleTreeModel, equal_rates

SOURCE = BASE / 'cohort/atlas_source/code/aln_nLB3'
OUT = Path(__file__).resolve().parent / 'atlas_results'
FINGERPRINT = hashlib.sha256(b''.join((Path(__file__).parent / name).read_bytes() for name in ('run_atlas.py', 'root_sensitivity.py', 'atlas_protocol.md'))).hexdigest()


def read_family(directory, suffix, root_index=0, common_mean_length=None):
    qs_path = directory / (directory.name + '.QS')
    labels = {}
    for line in qs_path.read_text().splitlines():
        parts = line.split()
        if not parts:
            continue
        if len(parts) != 2 or not parts[1].startswith('chains:'):
            raise ValueError('Malformed source state.')
        state = int(parts[1].split(':')[1])
        if state < 1 or (parts[0] in labels and labels[parts[0]] != state):
            raise ValueError('Ambiguous source state.')
        labels[parts[0]] = state
    tree_path = directory / ('mafft-dash.aln.' + suffix + '.rooted')
    archived_roots = list(Phylo.parse(tree_path, 'newick'))
    if not archived_roots:
        raise ValueError('No archived tree.')
    if len(archived_roots)>1:
        signatures=[]
        for rooted in archived_roots:
            tips=set(t.name for t in rooted.get_terminals())
            signature={}
            for clade in rooted.find_clades():
                if clade is rooted.root:continue
                left=tuple(sorted(t.name for t in clade.get_terminals()))
                right=tuple(sorted(tips-set(left)))
                split=min(left,right,key=lambda side:(len(side),side))
                signature[split]=signature.get(split,0)+float(clade.branch_length or 0)
            signatures.append(signature)
        for other in signatures[1:]:
            if set(other)!=set(signatures[0]) or any(not np.isclose(other[key],signatures[0][key],atol=5e-8,rtol=1e-7) for key in other):
                raise ValueError('Multiple archived roots are not equivalent weighted unrooted trees.')
    source_tree = archived_roots[root_index]
    graph = nx.Graph()
    graph.graph['archived_root_records']=len(archived_roots)
    clades = list(source_tree.find_clades(order='preorder'))
    identifiers = {clade: i for i, clade in enumerate(clades)}
    observed = {}
    names = set()
    for clade in clades:
        node = identifiers[clade]
        graph.add_node(node)
        if clade.is_terminal():
            if clade.name not in labels or clade.name in names:
                raise ValueError('Missing or duplicate tree-tip label.')
            names.add(clade.name)
            observed[node] = labels[clade.name]
        for child in clade.clades:
            length = child.branch_length
            if length is None or not np.isfinite(length) or length < 0:
                raise ValueError('Missing, negative or nonfinite branch length.')
            graph.add_edge(node, identifiers[child], length=float(length))
    if len(observed) < 10:
        raise ValueError('Fewer than ten mapped tips.')
    states = sorted(set(observed.values()))
    if len(states) < 2:
        raise ValueError('Monomorphic state map.')
    positive = [d['length'] for _, _, d in graph.edges(data=True) if d['length'] > 0]
    if not positive:
        raise ValueError('No positive branch length.')
    mean_length = float(np.mean(positive)) if common_mean_length is None else common_mean_length
    for _, _, data in graph.edges(data=True):
        data['length'] /= mean_length
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (qs_path, tree_path)}
    return graph, observed, states, mean_length, hashes


def analyse(job):
    family, suffix, error = job
    started = time.perf_counter()
    directory = SOURCE / family
    try:
        graph, observed, states, mean_length, hashes = read_family(directory, suffix)
        k = len(states)
        emissions = {}
        for node, state in observed.items():
            emission = np.full(k, error / (k - 1))
            emission[states.index(state)] = 1 - error
            emissions[node] = emission
        def make_model(log_rate):
            q, pi = equal_rates(k, math.exp(log_rate))
            return ReversibleTreeModel(graph, emissions, q, pi, states)
        def objective(log_rate):
            return -make_model(log_rate).log_likelihood(0)
        grid = np.linspace(math.log(1e-4), math.log(1e3), 61)
        losses = np.array([objective(value) for value in grid])
        best = int(np.argmin(losses))
        candidates = [(grid[best], losses[best])]
        minima = [i for i in range(1, len(grid)-1) if losses[i] <= losses[i-1] and losses[i] <= losses[i+1]]
        for index in minima:
            fit = minimize_scalar(objective, bounds=(grid[index-1], grid[index+1]), method='bounded', options={'xatol': 1e-6})
            if fit.success:
                candidates.append((fit.x, fit.fun))
        log_rate, loss = min(candidates, key=lambda pair: pair[1])
        model = make_model(log_rate)
        roots = model.declared_root_grid()
        continuous = model.continuous_root_candidates()
        continuous_delta = np.array([row['gains']-row['losses'] for row in continuous])
        continuous_gain = np.array([row['gains'] for row in continuous])
        gain = np.array([row['gains'] for row in roots])
        loss_counts = np.array([row['losses'] for row in roots])
        delta = gain - loss_counts
        totals = gain + loss_counts
        vertex_counts = model.counts_by_vertex_root()
        archived_counts=[vertex_counts[0]]
        for root_index in range(1,graph.graph['archived_root_records']):
            other_graph,other_observed,other_states,_,_=read_family(directory,suffix,root_index,mean_length)
            other_emissions={node:np.array([1-error if value==state else error/(k-1) for value in other_states]) for node,state in other_observed.items()}
            other_model=ReversibleTreeModel(other_graph,other_emissions,model.q,model.pi,other_states)
            archived_counts.append(other_model.counts_by_vertex_root()[0])
        oriented = list(nx.bfs_edges(graph, 0))
        endpoint = sum((model.endpoint_counts(u, v) for u, v in oriented), start=np.zeros(2))
        posterior = {node: model.node_posterior(node) for node in graph}
        thresholds = []
        for cutoff in (0.51, 0.67, 0.80, 0.90):
            supported = [(u,v) for u,v in oriented if posterior[u].max() >= cutoff and posterior[v].max() >= cutoff]
            up = sum(int(posterior[v].argmax() > posterior[u].argmax()) for u,v in supported)
            down = sum(int(posterior[v].argmax() < posterior[u].argmax()) for u,v in supported)
            thresholds.append({'cutoff': cutoff, 'supported_edges': len(supported), 'gains': up, 'losses': down})
        ll = [model.log_likelihood(node) for node in graph]
        summary = {
            'family': family, 'tree': suffix, 'source_error': error, 'status': 'executed',
            'tips': len(observed), 'states': ','.join(map(str, states)), 'edges': graph.number_of_edges(),
            'mean_original_branch': mean_length, 'exit_rate_per_mean_edge': math.exp(log_rate),
            'exit_rate_per_substitution': math.exp(log_rate) / mean_length, 'log_likelihood': -loss,
            'lower_boundary_supported': bool(losses[0] - loss < 1.92),
            'upper_boundary_supported': bool(losses[-1] - loss < 1.92),
            'upper_plateau': bool(losses[-1] - loss < 0.01),
            'root_loglikelihood_spread': max(ll) - min(ll),
            'total_jump_spread': float(totals.max() - totals.min()),
            'total_jumps': float(totals[0]), 'mad_root_gains': float(vertex_counts[0][0]),
            'mad_root_losses': float(vertex_counts[0][1]),
            'archived_root_records':graph.graph['archived_root_records'],
            'archived_root_minimum_gain_minus_loss':float(min(x[0]-x[1] for x in archived_counts)),
            'archived_root_maximum_gain_minus_loss':float(max(x[0]-x[1] for x in archived_counts)),
            'minimum_grid_gains': float(gain.min()), 'maximum_grid_gains': float(gain.max()),
            'minimum_grid_gain_minus_loss': float(delta.min()), 'maximum_grid_gain_minus_loss': float(delta.max()),
            'grid_direction_reversal': bool(delta.min() < -1e-8 and delta.max() > 1e-8),
            'minimum_continuous_gains': float(continuous_gain.min()),
            'maximum_continuous_gains': float(continuous_gain.max()),
            'minimum_continuous_gain_minus_loss': float(continuous_delta.min()),
            'maximum_continuous_gain_minus_loss': float(continuous_delta.max()),
            'continuous_direction_reversal': bool(continuous_delta.min() < -1e-8 and continuous_delta.max() > 1e-8),
            'continuous_candidate_count': len(continuous),
            'root_near_cancellation_edges': sum(r['near_cancellation'] for r in model.root_diagnostics.values()),
            'grid_extremum_error': float(max(gain.min()-continuous_gain.min(), continuous_gain.max()-gain.max(), 0)),
            'root_grid_size': len(roots), 'endpoint_gains': float(endpoint[0]), 'endpoint_losses': float(endpoint[1]),
            'elapsed_seconds': time.perf_counter() - started,
        }
        detail = {'summary': summary, 'thresholds': thresholds, 'source_hashes': hashes,
                  'profile': [{'exit_rate': math.exp(x), 'log_likelihood': -y} for x,y in zip(grid,losses)], 'roots': roots,
                  'continuous_root_candidates': continuous,
                  'archived_root_counts':[{'root_record':i+1,'gains':float(x[0]),'losses':float(x[1])} for i,x in enumerate(archived_counts)],
                  'root_numeric_diagnostics': [{'u':u,'v':v,**d} for (u,v),d in model.root_diagnostics.items()]}
        detail['analysis_fingerprint'] = FINGERPRINT
        return detail
    except Exception as error_obj:
        return {'analysis_fingerprint': FINGERPRINT, 'summary': {'family': family, 'tree': suffix, 'source_error': error, 'status': 'excluded_or_failed',
                            'reason': type(error_obj).__name__ + ': ' + str(error_obj)}}


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--limit', type=int, default=0)
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--errors', default='0,0.05,0.15,0.30')
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    families = sorted(p.name for p in SOURCE.iterdir() if p.is_dir())
    if args.limit:
        families = families[:args.limit]
    jobs = [(family, tree, float(error)) for family in families for tree in ('treefile', 'contree') for error in args.errors.split(',')]
    pending = []
    for job in jobs:
        path = OUT / f'{job[0]}_{job[1]}_{job[2]:.2f}.json'
        if not path.exists():
            pending.append(job)
        elif json.loads(path.read_text()).get('analysis_fingerprint') != FINGERPRINT:
            previous = json.loads(path.read_text()).get('analysis_fingerprint', 'initial_pilot')
            archive = OUT / 'prior_runs' / previous
            archive.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, archive / path.name)
            pending.append(job)
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for i, result in enumerate(executor.map(analyse, pending), 1):
            summary = result['summary']
            path = OUT / f"{summary['family']}_{summary['tree']}_{summary['source_error']:.2f}.json"
            path.write_text(json.dumps(result, indent=2), encoding='utf-8')
            if i % 20 == 0 or i == len(pending):
                print(json.dumps({'finished_this_run': i, 'pending_this_run': len(pending), 'family': summary['family'], 'status': summary['status']}), flush=True)
    results = [json.loads((OUT / f'{f}_{t}_{e:.2f}.json').read_text()) for f,t,e in jobs]
    write_csv(OUT / 'family_results.csv', [r['summary'] for r in results])
    write_csv(OUT / 'threshold_sensitivity.csv', [{**{k:r['summary'][k] for k in ['family','tree','source_error']},**v} for r in results for v in r.get('thresholds',[])])
    print(json.dumps({'completed': len(results), 'executed': sum(r['summary']['status']=='executed' for r in results)}))


if __name__ == '__main__':
    main()
