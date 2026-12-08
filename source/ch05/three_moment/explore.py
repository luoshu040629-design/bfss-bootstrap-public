from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog, minimize_scalar

R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/three_moment'
R.mkdir(parents=True,exist_ok=True)
d=json.loads(Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/generalN/spectral-and-response-bounds.json'.read_text())
Vlo,Vhi=map(float,d['Inputs']['V']);Su=float(d['Inputs']['s1'][1]);B=float(d['Inputs']['x2'][1])/4

def solve(sig,p,side):
    sign=1 if side=='upper' else -1
    y=np.unique(np.r_[np.geomspace(1e-5,1e4,3500),np.linspace(.001,10,2500)])
    cost=np.array([B/sig,Vhi,-Vlo,sig*Su])
    for iteration in range(12):
        target=sign*y**(p-1)*np.exp(-y*y)
        mat=np.array([1/y,np.ones_like(y),-np.ones_like(y),y]).T
        sol=linprog(cost,A_ub=-mat,b_ub=-target,bounds=[(0,None)]*4,method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        assert sol.success,sol.message
        a,bpos,bneg,c=sol.x;b=bpos-bneg
        grid=np.geomspace(1e-7,1e6,14000)
        def H(t):return a+b*t+c*t*t-sign*t**p*np.exp(-t*t)
        vals=H(grid)
        ix=np.flatnonzero((vals[1:-1]<vals[:-2])&(vals[1:-1]<vals[2:]))+1
        added=[]
        for j in ix:
            q=minimize_scalar(H,bounds=(grid[j-1],grid[j+1]),method='bounded',options={'xatol':1e-14})
            if q.fun<-1e-11:added.append(q.x)
        if not added:break
        y=np.unique(np.r_[y,added])
    return {'sigma':sig,'p':p,'side':side,'bound':sign*sol.fun/(sig if p==2 else 1),'a':a,'b':b,'c':c,'iterations':iteration+1,'minimum_sampled_H':float(min(vals)),'contacts':grid[ix].tolist()}

results=[]
for sig in [.1,.2,.5,1.0]:
    for p in [1,2]:
        for side in ['lower','upper']:
            q=solve(sig,p,side);results.append(q);print(json.dumps(q),flush=True)
(R/'exploration.json').write_text(json.dumps(results,indent=2))
