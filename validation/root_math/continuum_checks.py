"""Independent derivative and high-precision stationary-root checks."""

from decimal import Decimal, localcontext
import hashlib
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
from scipy.optimize import brentq, minimize_scalar
from root_sensitivity import ReversibleTreeModel,equal_rates


def coefficients(q,pi,mu,nu,order):
    k=len(pi)
    projection=np.full((k,k),1/k)
    residual=np.eye(k)-projection
    off=q.copy();np.fill_diagonal(off,0)
    sign=np.where(order[None,:]>order[:,None],1.,-1.)
    jump=off*sign
    left=pi*mu
    return (float(left@projection@jump@residual@nu),
            float(left@residual@jump@projection@nu),
            float(left@residual@jump@residual@nu)),jump


def decimal_stationary_roots(coefs,a,t):
    with localcontext() as ctx:
        ctx.prec=80
        aa,bb,cc=(Decimal(str(x)) for x in coefs)
        rate=Decimal(str(a));length=Decimal(str(t))
        dd=(-rate*length/2).exp()*cc
        if aa==0:
            roots=[] if dd==0 else [-bb/dd]
        else:
            discriminant=dd*dd-4*aa*bb
            if discriminant<0:
                roots=[]
            else:
                square=discriminant.sqrt()
                stable=-(dd+(square if dd>=0 else -square))/2
                roots=[stable/aa]
                if stable:
                    roots.append(bb/stable)
        x=[]
        for z in roots:
            if z<=0:
                continue
            position=length/2+z.ln()/rate
            if 0<position<length:
                x.append(float(position))
        return sorted(set(x))


def main():
    source=EXPANSION/'math/root_sensitivity.py'
    initial=hashlib.sha256(source.read_bytes()).hexdigest()
    rng=np.random.default_rng(82731)
    cases=[]
    settings=[(k,scale,t) for k in [2,3,5] for scale,t in [(.4,.3),(1.,2.),(2.,5.)]]
    for index,(k,scale,t) in enumerate(settings):
        q,pi=equal_rates(k,scale)
        order=rng.permutation(k)
        mu=rng.dirichlet(np.full(k,.8));nu=rng.dirichlet(np.full(k,.8))
        if index==1:
            mu=np.array([.9,.1]);nu=np.array([.6,.4]);order=np.arange(2)
        g=nx.Graph();g.add_edge(0,1,length=t)
        model=ReversibleTreeModel(g,{0:mu,1:nu},q,pi,order)
        coef,jump=coefficients(q,pi,mu,nu,order)
        a=k*scale/(k-1)
        roots=decimal_stationary_roots(coef,a,t)
        production_roots=[fraction*t for fraction in model.stationary_root_fractions(0,1)]
        z=float((pi*mu)@expm(q*t)@nu)
        def derivative(x):
            return -float((pi*mu)@expm(q*x)@jump@expm(q*(t-x))@nu)/z
        def gain(x):
            return float(model.counts_at_edge_root(0,1,x/t)[0])
        numerical_errors=[]
        for fraction in [.07,.19,.37,.59,.83,.94]:
            x=t*fraction;h=max(1e-7,1e-5*t)
            difference=(gain(x+h)-gain(x-h))/(2*h)
            numerical_errors.append(abs(difference-derivative(x)))
        candidate=[0.,*roots,t]
        vals=[gain(x) for x in candidate]
        production_values=[row['gains'] for row in model.continuous_root_candidates()]
        dense=np.linspace(0,t,1001)
        dvals=np.array([derivative(x) for x in dense])
        bracketed=[]
        for lo,hi,dl,dh in zip(dense[:-1],dense[1:],dvals[:-1],dvals[1:]):
            if dl*dh<0:
                bracketed.append(float(brentq(derivative,lo,hi,xtol=1e-13)))
        optimum_min=minimize_scalar(gain,bounds=(0,t),method='bounded',options={'xatol':1e-12})
        optimum_max=minimize_scalar(lambda x:-gain(x),bounds=(0,t),method='bounded',options={'xatol':1e-12})
        cases.append({'states':k,'scale':scale,'length':t,'order':order.tolist(),'mu':mu.tolist(),'nu':nu.tolist(),
                      'coefficients_A0_B0_C0':list(coef),'decimal_stationary_positions':roots,'independent_bracketed_positions':bracketed,
                      'production_stationary_positions':production_roots,
                      'production_candidate_minimum_gains':min(production_values),
                      'production_candidate_maximum_gains':max(production_values),
                      'production_minimum_error':abs(min(production_values)-min(vals)),
                      'production_maximum_error':abs(max(production_values)-max(vals)),
                      'max_derivative_finite_difference_error':max(numerical_errors),
                      'stationary_residual_max':max([abs(derivative(x)) for x in roots],default=0),
                      'candidate_minimum_gains':min(vals),'candidate_maximum_gains':max(vals),
                      'bounded_minimum_gains':float(optimum_min.fun),'bounded_maximum_gains':float(-optimum_max.fun),
                      'minimum_vs_optimization_excess':min(vals)-float(optimum_min.fun),
                      'maximum_vs_optimization_deficit':float(-optimum_max.fun)-max(vals)})
    # A long-edge analytic example defeats uncentered exp(-a*t) coefficients.
    q,pi=equal_rates(2,1.)
    mu=np.array([.9,.1]);nu=np.array([.6,.4])
    coef,_=coefficients(q,pi,mu,nu,np.arange(2))
    longs=[]
    for t in [2.,100.,400.,1000.]:
        roots=decimal_stationary_roots(coef,2.,t)
        expected=t/2+math.log(4)/4
        g=nx.Graph();g.add_edge(0,1,length=t)
        model=ReversibleTreeModel(g,{0:mu,1:nu},q,pi)
        production_roots=[fraction*t for fraction in model.stationary_root_fractions(0,1)]
        longs.append({'length':t,'stationary_positions':roots,'analytic_expected_position':expected,
                      'production_stationary_positions':production_roots,
                      'location_error':abs(roots[0]-expected) if roots else None,
                      'uncentered_exp_minus_at':math.exp(-2*t)})
    degeneracies=[]
    q,pi=equal_rates(4,3.)
    mu=np.array([.49,0.,0.,.51]);nu=np.array([0.,.75,0.,.25])
    for t in [2.,10.,100.,1000.]:
        g=nx.Graph();g.add_edge(0,1,length=t)
        model=ReversibleTreeModel(g,{0:mu,1:nu},q,pi)
        expected_fraction=1+math.log(6/49)/(4*t)
        correct=[model.counts_at_edge_root(0,1,x)[0] for x in [0.,expected_fraction,1.]]
        production=[row['gains'] for row in model.continuous_root_candidates()]
        degeneracies.append({'length':t,'exact_stationary_fraction':expected_fraction,
                            'production_stationary_fractions':model.stationary_root_fractions(0,1),
                            'near_cancellation':model.root_diagnostics[0,1]['near_cancellation'],
                            'gain_minimum_error':float(abs(min(production)-min(correct))),
                            'gain_maximum_error':float(abs(max(production)-max(correct))),
                            'note':'Exact coefficient A0=0; the original-input stationary location may be lost after floating message normalization.'})
    randomized=[]
    for index in range(40):
        k=int(rng.integers(2,8));scale=float(np.exp(rng.uniform(-3,2)))
        t=float(np.exp(rng.uniform(-6,6)))
        q,pi=equal_rates(k,scale)
        mu=rng.dirichlet(np.full(k,.2));nu=rng.dirichlet(np.full(k,.2));order=rng.permutation(k)
        g=nx.Graph();g.add_edge(0,1,length=t)
        model=ReversibleTreeModel(g,{0:mu,1:nu},q,pi,order)
        candidates=[row['gains'] for row in model.continuous_root_candidates()]
        dense=[model.counts_at_edge_root(0,1,float(x))[0] for x in np.linspace(0,1,1001)]
        randomized.append({'states':k,'scale':scale,'length':t,'elapsed_exit_rate':scale*t,
                           'minimum_grid_escape':float(max(0,min(candidates)-min(dense))),
                           'maximum_grid_escape':float(max(0,max(dense)-max(candidates))),
                           'candidates':len(candidates),'near_cancellation':model.root_diagnostics[0,1]['near_cancellation']})
    payload={'source_sha256_at_start':initial,'source_sha256_at_end':hashlib.sha256(source.read_bytes()).hexdigest(),
             'finite_cases':cases,'long_edge_cases':longs,
             'degenerate_exact_linear_cases':degeneracies,'randomized_dense_enclosure':randomized,
             'limits':'Finite numerical cases validate the implementation checks. Quadratic derivation establishes candidate completeness only for the specified homogeneous equal-rates model.'}
    (HERE/'continuum_results.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
    print(json.dumps({'case_count':len(cases),'max_finite_difference_error':max(r['max_derivative_finite_difference_error'] for r in cases),
                      'max_stationary_residual':max(r['stationary_residual_max'] for r in cases),
                      'max_production_range_error':max(max(r['production_minimum_error'],r['production_maximum_error']) for r in cases),
                      'max_dense_escape':max(max(r['minimum_grid_escape'],r['maximum_grid_escape']) for r in randomized),
                      'degenerate_cases':degeneracies,'long_cases':longs},indent=2))


if __name__=='__main__':
    main()
