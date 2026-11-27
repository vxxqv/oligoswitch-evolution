"""A stationary reversible bridge whose root extremum is off the quartile grid."""

import json
import math
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
EXPANSION=HERE.parents[1]
sys.path.insert(0,str(EXPANSION/'dependencies'))
sys.path.insert(0,str(EXPANSION/'math'))
import networkx as nx
import numpy as np
from scipy.linalg import expm
from root_sensitivity import ReversibleTreeModel,equal_rates

g=nx.Graph();g.add_edge('left','right',length=2.)
q,pi=equal_rates(2,1.)
emissions={'left':np.array([.9,.1]),'right':np.array([.6,.4])}
m=ReversibleTreeModel(g,emissions,q,pi)
# For P(root=1|data), the variable numerator terms are
# -.2*exp(-2*x) -.05*exp(-2*(2-x)); its maximum occurs here.
x_star=1+math.log(4)/4
fraction=x_star/2
grid=m.declared_root_grid()
grid_min=min(r['gains'] for r in grid)
star=m.counts_at_edge_root('left','right',fraction)
left=expm(q*x_star)@emissions['left']
right=expm(q*(2-x_star))@emissions['right']
posterior=pi*left*right;posterior/=posterior.sum()
joint=pi[:,None]*emissions['left'][:,None]*expm(q*2)*emissions['right'][None,:]
joint/=joint.sum()
endpoint_state_sum=joint[1,:].sum()+joint[:,1].sum()
expected_signed=endpoint_state_sum-2*posterior[1]
result={'edge_length':2.,'q':q.tolist(),'stationary':pi.tolist(),'emissions':{k:v.tolist() for k,v in emissions.items()},
        'analytical_extremum_distance_from_left':x_star,'analytical_extremum_fraction':fraction,
        'declared_grid':grid,'grid_minimum_gains':grid_min,'off_grid_gains':float(star[0]),
        'off_grid_losses':float(star[1]),'gain_minimum_missed_by_grid':grid_min-float(star[0]),
        'analytical_signed_count':float(expected_signed),'implemented_signed_count':float(star[0]-star[1]),
        'interpretation':'The finite vertex-plus-quartile root range is not a bound over every continuous edge root.'}
(HERE/'grid_counterexample.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
