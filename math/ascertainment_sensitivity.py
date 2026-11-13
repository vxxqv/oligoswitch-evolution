from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import json
import math
import shutil
import sys

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'dependencies'))
import numpy as np
from scipy.optimize import minimize_scalar
from root_sensitivity import ReversibleTreeModel,equal_rates
from run_atlas import read_family,SOURCE

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'ascertainment_results'
FINGERPRINT=hashlib.sha256(b''.join((ROOT/name).read_bytes() for name in ['ascertainment_sensitivity.py','root_sensitivity.py','run_atlas.py','ascertainment_protocol.md'])).hexdigest()

def analyse(job):
    family,error=job
    graph,observed,states,mean_length,hashes=read_family(SOURCE/family,'treefile')
    k=len(states)
    emissions={node:np.array([1-error if value==state else error/(k-1) for value in states]) for node,state in observed.items()}
    constant={node:np.array([1-error]+[error/(k-1)]*(k-1)) for node in observed}
    def models(log_rate):
        q,pi=equal_rates(k,math.exp(log_rate))
        return ReversibleTreeModel(graph,emissions,q,pi,states),ReversibleTreeModel(graph,constant,q,pi,states)
    def objective(log_rate):
        original,constant_model=models(log_rate)
        log_constant=math.log(k)+constant_model.log_likelihood()
        probability_variable=-math.expm1(log_constant)
        if not 0<probability_variable<=1:
            raise ValueError('Invalid ascertainment probability.')
        return -original.log_likelihood()+math.log(probability_variable)
    grid=np.linspace(math.log(1e-4),math.log(1e3),61)
    loss=np.array([objective(x) for x in grid])
    best=int(loss.argmin());candidates=[(grid[best],loss[best])]
    for i in range(1,len(grid)-1):
        if loss[i]<=loss[i-1] and loss[i]<=loss[i+1]:
            fit=minimize_scalar(objective,bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-6})
            if fit.success:candidates.append((fit.x,fit.fun))
    log_rate,value=min(candidates,key=lambda x:x[1])
    model,constant_model=models(log_rate)
    roots=model.continuous_root_candidates()
    delta=np.array([r['gains']-r['losses'] for r in roots])
    counts=model.counts_by_vertex_root()[0]
    return {'summary':{'family':family,'tree':'treefile','source_error':error,
            'conditional_exit_rate':math.exp(log_rate),'conditional_log_likelihood':-value,
            'probability_variable':-math.expm1(math.log(k)+constant_model.log_likelihood()),
            'lower_boundary_supported':bool(loss[0]-value<1.92),'upper_boundary_supported':bool(loss[-1]-value<1.92),
            'conditional_mad_gains':float(counts[0]),'conditional_mad_losses':float(counts[1]),
            'conditional_total_jumps':float(counts.sum()),
            'conditional_minimum_gain_minus_loss':float(delta.min()),'conditional_maximum_gain_minus_loss':float(delta.max()),
            'conditional_direction_reversal':bool(delta.min()<-1e-8 and delta.max()>1e-8)},
            'profile':[{'exit_rate':math.exp(x),'conditional_log_likelihood':-y} for x,y in zip(grid,loss)],
            'source_hashes':hashes,'analysis_fingerprint':FINGERPRINT}

def main():
    OUT.mkdir(exist_ok=True)
    with (ROOT/'atlas_results/family_results.csv').open() as stream:
        rows=list(csv.DictReader(stream))
    jobs=[(r['family'],float(r['source_error'])) for r in rows if r['status']=='executed' and r['tree']=='treefile' and float(r['source_error']) in [0,.15]]
    pending=[]
    for job in jobs:
        path=OUT/f'{job[0]}_{job[1]:.2f}.json'
        if not path.exists():pending.append(job)
        elif json.loads(path.read_text()).get('analysis_fingerprint')!=FINGERPRINT:
            old=json.loads(path.read_text()).get('analysis_fingerprint','initial')
            archive=OUT/'prior_runs'/old;archive.mkdir(parents=True,exist_ok=True)
            shutil.copy2(path,archive/path.name);pending.append(job)
    with ProcessPoolExecutor(max_workers=3) as executor:
        for i,result in enumerate(executor.map(analyse,pending),1):
            row=result['summary'];(OUT/f"{row['family']}_{row['source_error']:.2f}.json").write_text(json.dumps(result,indent=2))
            if i%25==0:print(json.dumps({'complete':i,'total':len(pending)}),flush=True)
    summaries=[json.loads((OUT/f'{f}_{e:.2f}.json').read_text())['summary'] for f,e in jobs]
    with (OUT/'ascertainment_results.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(summaries[0]));writer.writeheader();writer.writerows(summaries)
    print(json.dumps({'complete':len(summaries)}))

if __name__=='__main__':main()
