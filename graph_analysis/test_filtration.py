import math
import networkx as nx
import numpy as np
from filtration import graph_at,metrics,connectivity_threshold,filtration_integrals,edge_margin


def test_threshold_and_integrals_by_known_triangle():
    nodes=list('abc');births={('a','b'):4.,('b','c'):5.,('a','c'):6.}
    assert connectivity_threshold(nodes,births)==(5.,False)
    result=filtration_integrals(nodes,births,3.,7.)
    np.testing.assert_allclose(list(result.values()),[.5,1.75,.25])
    assert metrics(graph_at(nodes,births,6))['cycle_rank']==1


def test_laplacian_rank_independently_counts_components():
    for graph in nx.graph_atlas_g():
        if len(graph)==0:continue
        rank=np.linalg.matrix_rank(nx.laplacian_matrix(graph).toarray().astype(float),tol=1e-9)
        result=metrics(graph)
        assert result['components']==len(graph)-rank
        assert result['cycle_rank']==graph.number_of_edges()-rank


def test_chain_relabelling_and_distance_perturbation_bound():
    rng=np.random.default_rng(20261127)
    positions=rng.normal(size=(7,4,3))
    def births(points):
        return {(i,j):np.sort(np.linalg.norm(points[i,:,None]-points[j,None,:],axis=-1).ravel())[2]
                for i in range(7) for j in range(i+1,7)}
    original=births(positions)
    movement=rng.normal(size=positions.shape)
    movement*=.02/np.linalg.norm(movement,axis=-1)[...,None]
    altered=births(positions+movement)
    assert max(abs(original[k]-altered[k]) for k in original)<=.04+1e-12
    for radius in np.linspace(.5,3,101):
        if edge_margin(original,radius,8)>.04:
            assert set(graph_at(range(7),original,radius).edges())==set(graph_at(range(7),altered,radius).edges())
    mapping={i:f'chain_{6-i}' for i in range(7)}
    renamed={(mapping[i],mapping[j]):v for (i,j),v in original.items()}
    assert metrics(graph_at(range(7),original,1.5))==metrics(graph_at(mapping.values(),renamed,1.5))


def test_censoring_and_monomer():
    value,censored=connectivity_threshold([0,1],{(0,1):float('inf')})
    assert math.isnan(value) and censored
    value,censored=connectivity_threshold([0],{})
    assert math.isnan(value) and not censored
