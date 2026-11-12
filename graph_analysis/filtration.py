import math
import networkx as nx
import numpy as np


def graph_at(nodes, births, radius):
    graph = nx.Graph()
    graph.add_nodes_from(nodes)
    graph.add_edges_from((u,v) for (u,v),value in births.items() if value <= radius)
    return graph


def metrics(graph):
    n,m = graph.number_of_nodes(),graph.number_of_edges()
    components = nx.number_connected_components(graph)
    degrees = np.array([d for _,d in graph.degree()])
    return {'subunits':n,'edges':m,'components':components,'cycle_rank':m-n+components,
            'degree_variance':float(np.var(degrees)), 'transitivity':nx.transitivity(graph),
            'density':nx.density(graph)}


def connectivity_threshold(nodes, births, censor=8.0):
    graph = graph_at(nodes,births,censor)
    if len(graph)==1:
        return math.nan,False
    if not nx.is_connected(graph):
        return math.nan,True
    nx.set_edge_attributes(graph,{edge:births[edge] for edge in births if graph.has_edge(*edge)},'weight')
    tree=nx.minimum_spanning_tree(graph)
    return max(d['weight'] for _,_,d in tree.edges(data=True)),False


def filtration_integrals(nodes,births,low=3.5,high=8.0):
    points=sorted({low,high,*[b for b in births.values() if low < b < high]})
    connected,components,cycles=0.0,0.0,0.0
    for left,right in zip(points[:-1],points[1:]):
        current=metrics(graph_at(nodes,births,(left+right)/2))
        length=right-left
        connected+=length*(current['components']==1)
        components+=length*current['components']
        cycles+=length*current['cycle_rank']
    return {'connected_radius_fraction':connected/(high-low),
            'mean_components_over_radius':components/(high-low),
            'mean_cycle_rank_over_radius':cycles/(high-low)}


def edge_margin(births,radius=5.0,censor=8.0):
    finite=[abs(value-radius) for value in births.values() if np.isfinite(value)]
    return min(finite+[censor-radius])
