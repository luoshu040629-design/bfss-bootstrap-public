"""Polish a stalled full-SDP certificate in its affine constraint space."""
import json
import sys
import numpy as np
from scipy import linalg,optimize,sparse
from compact import load_model
from prepare import folder
out=folder(8)
def inspect(x,blocks,grad=False):
    features=[];mins=[];loss=0.
    for ix,(d,B,b) in enumerate(blocks):
        i,j=np.tril_indices(d);m=np.empty((d,d));m[i,j]=B@x+b;m[j,i]=m[i,j]
        if grad:e,v=linalg.eigh(m,check_finite=False)
        else:e=linalg.eigvalsh(m,check_finite=False)
        mins.append(e[0]);loss+=np.square(np.minimum(e,0.)).sum()
        if grad:
            for idx in np.flatnonzero(e < -1e-9):
                w=v[i,idx]*v[j,idx]*np.where(i==j,1.,2.)
                features.append((e[idx],ix,w))
    if grad:
        features=[(e,np.asarray(blocks[ix][1].T@w).ravel()) for e,ix,w in sorted(features,key=lambda item:item[0])[:150]]
    return mins,loss,features
def repair(t,part,sign,source=None):
    key=f'{part}-sign{sign}-t{t}';dst=out/'cone-repair'/key;dst.mkdir(exist_ok=True,parents=True)
    n,ell,A,c,blocks=load_model(out,part,sign,t)
    folder=source or out
    row=json.loads((folder/(key+'-result.json')).read_text());x=np.load(folder/(key+'-certificate.npz'))['values']
    if row['Passed']:return
    lift=sparse.load_npz(out/f'terminal-lift-{part}.npz')
    F=(A[-928:]@lift).toarray()
    D=np.vstack([F,lift.getrow(ell).toarray()]);scale=np.maximum(np.linalg.norm(D,axis=1),1e-12);D/=scale[:,None]
    U,s,V=linalg.svd(D,full_matrices=False,check_finite=False)
    keep=s>max(1,s[0])*1e-14;U=U[:,keep];s=s[keep];Q=V[:len(s)]
    del D,F,V
    # Keep the objective fixed while correcting the static identity.
    for _ in range(3):
        x-=lift@(Q.T@((U.T@(np.r_[(A@x+c)[-928:],0]/scale))/s))
    best=(np.inf,x.copy());history=[]
    for k in range(32):
        mins,loss,features=inspect(x,blocks,True);viol=max(0.,-min(mins));res=max(abs(A@x+c))
        history.append([float(viol),float(res)]);print(k,viol,res,len(features),flush=True)
        if res<=1e-8 and viol<best[0]:best=viol,x.copy()
        if res<=1e-9 and viol<5e-9:break
        if not features:break
        items=sorted(features,key=lambda q:q[0])[:150]
        d=np.asarray([a for a,_ in items])
        L=np.asarray((lift.T@np.stack([b for _,b in items]).T).T)
        L-=(L@Q.T)@Q
        norms=np.linalg.norm(L,axis=1);live=norms>1e-10
        if not any(live):break
        L=L[live]/norms[live,None];rhs=(-d[live]+1e-10)/norms[live];unit=np.max(rhs);rhs/=unit
        G=L@L.T+1e-7*np.eye(len(rhs))
        def lossdual(u):
            gu=G@u;return .5*u@gu-rhs@u,gu-rhs
        sol=optimize.minimize(lossdual,np.zeros(len(rhs)),jac=True,method='L-BFGS-B',bounds=[(0,None)]*len(rhs),options={'maxiter':250,'ftol':1e-13,'gtol':1e-9})
        step=lift@(L.T@sol.x)*unit
        choices=[]
        for alpha in [1.,.5,.25,.125,.0625]:
            trial=x+alpha*step;me,le,_=inspect(trial,blocks);choices.append((le,-min(me),trial))
        le,v,new=min(choices,key=lambda a:a[0])
        if le>=loss*(1-1e-7):break
        x=new
    x=best[1];m,_,_=inspect(x,blocks);res=float(max(abs(A@x+c)));viol=float(max(0.,-min(m)))
    row.update(Passed=bool(res<=1e-8 and viol<1e-7),OriginalEqualityResidual=res,MaximumPSDViolation=viol,
               OriginalMinimumEigenvalues=list(map(float,m)),Bound=sign*x[ell]/9,OptimizationQualified=False,
               ConeRepair=dict(Method='projected Rayleigh-quotient corrections with fixed objective',History=history))
    (dst/(key+'-result.json')).write_text(json.dumps(row,indent=2));np.savez_compressed(dst/(key+'-certificate.npz'),values=x)
    print(row['Passed'],row['Bound'],viol,res)
if __name__=='__main__':
    from pathlib import Path
    repair(float(sys.argv[1]),sys.argv[2],int(sys.argv[3]),Path(sys.argv[4]) if len(sys.argv)>4 else None)
