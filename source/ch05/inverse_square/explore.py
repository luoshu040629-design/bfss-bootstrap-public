"""Discovery only: sampled dual LP for Gaussian current responses."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog, minimize_scalar

R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/inverse_square'
cube=2**(1/3)
VL=9.9790178/56+1/32; VU=9.9791790/56+1/32
BL=8.074159/(72*cube*cube); BU=8.074275/(72*cube*cube)
SU=17.112636/(16*cube)
R2U=(8.074275**2*(8*800.628))**(1/3)
T=(8*R2U-18*17.112328)/(3168*cube**4)

def solve(sig,p,side='lower'):
    sign=1 if side=='upper' else -1
    y=np.unique(np.r_[np.geomspace(.0001,2000,4500),np.linspace(.001,12,3500)])
    cost=np.array([T/sig**2,BU/sig,-BL/sig,VU,-VL,sig*SU])
    for iteration in range(12):
        target=sign*y**(p-1)*np.exp(-y*y)
        mat=np.array([1/y**2,1/y,-1/y,np.ones_like(y),-np.ones_like(y),y]).T
        sol=linprog(cost,A_ub=-mat,b_ub=-target,bounds=[(0,None)]*6,method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        assert sol.success,sol.message
        alpha,ap,an,bp,bn,c=sol.x; a=ap-an; b=bp-bn
        grid=np.geomspace(.000001,1e5,18000)
        def H(t):return alpha+a*t+b*t*t+c*t**3-sign*t**(p+1)*np.exp(-t*t)
        vals=H(grid)
        ix=np.flatnonzero((vals[1:-1]<vals[:-2])&(vals[1:-1]<vals[2:]))+1
        contacts=[];added=[]
        for j in ix:
            q=minimize_scalar(H,bounds=(grid[j-1],grid[j+1]),method='bounded',options={'xatol':1e-14})
            if q.fun<1e-5:contacts.append(q.x)
            if q.fun<-1e-12:added.append(q.x)
        if not added:break
        y=np.unique(np.r_[y,added])
    return {'sigma':sig,'p':p,'side':side,'bound':sign*sol.fun/(sig if p==2 else 1),'alpha':alpha,'a':a,'b':b,'c':c,'contacts':contacts,'iterations':iteration+1}

if __name__=='__main__':
    print('INPUTS',json.dumps({'VL':VL,'VU':VU,'BL':BL,'BU':BU,'SU':SU,'T':T}),flush=True)
    rows=[]
    for sig in [.4,.5,.75,1,1.25]:
        for p in [1,2]:
            for side in ['lower','upper']:
                row=solve(sig,p,side);rows.append(row);print(json.dumps(row),flush=True)
    (R/'exploration.json').write_text(json.dumps(rows,indent=2))
