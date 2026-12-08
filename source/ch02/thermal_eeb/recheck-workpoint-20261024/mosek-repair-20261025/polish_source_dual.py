"""Repair the dual in original source coordinates, including all equalities.

Both equality multipliers and PSD weights are corrected together. This avoids
the approximate nullspace quotient when repairing the 139-channel model.
The original primal is retained and acceptance uses the unchanged audit.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import argparse,json,sys,time,shutil
HERE=Path(__file__).resolve().parent;WORK=HERE.parent;ROOT=WORK.parent
sys.path[:0]=[str(ROOT),str(ROOT/'gmp-full-20261020/multicore/hpc'),'D:/CodexRuns/bfss-level8-static/numeric-audit-deps']
import numpy as np
from scipy import sparse,linalg
from scipy.sparse.linalg import lsmr,splu
from thermal_model import unpack
from objective_spec import OBJECTIVE_ROWS


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--channels',type=int,choices=[51,139],required=True)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--direction',choices=['lower','upper'],required=True)
    p.add_argument('--iterations',type=int,default=8)
    p.add_argument('--cache',type=Path,help='Original matrices evaluated at this workpoint')
    p.add_argument('--target',type=float,help='Candidate objective before the first full audit')
    a=p.parse_args();out=a.output;out.mkdir(parents=True,exist_ok=True)
    cache=WORK/'fermion-within8-20261025/original-cache' if a.channels==51 else ROOT/'gmp-full-20261020/multicore/hpc/finiteN-method-20261019/rank-refinement/original-cache'
    if a.cache:cache=a.cache
    E=sparse.load_npz(cache/'E.npz');G=sparse.load_npz(cache/'G.npz');O=sparse.load_npz(cache/'O.npz')
    O=sparse.vstack([O,O[1]+O[2]],format='csr')
    arr=np.load(cache/'arrays.npz');h,f,o=arr['h'],arr['f'],np.r_[arr['o'],arr['o'][1]+arr['o'][2]]
    info=json.loads((a.source/'model-summary.json').read_text())
    result=json.loads((a.source/f'{a.direction}-solver.json').read_text());objective=result['objective'];k=OBJECTIVE_ROWS[objective]
    target=a.target if a.target is not None else float(json.loads((a.source/f'{a.direction}-audit.json').read_text())['objective_primal'])
    sign=1 if a.direction=='lower' else -1
    c=O[k].toarray().ravel();lam=np.loadtxt(a.source/f'{a.direction}-lambda.txt');w=np.loadtxt(a.source/f'{a.direction}-w.txt')
    rs=1/np.maximum(np.sqrt(np.asarray(E.power(2).sum(axis=1)).ravel()),1e-30)
    dims=info['dimensions'];pairs=[np.tril_indices(n) for n in dims]
    factor=np.concatenate([np.where(i==j,1.,np.sqrt(2.)) for i,j in pairs])
    mag=np.maximum(abs(f),np.asarray(abs(G).max(axis=1).toarray()).ravel())
    scale=[];at=0
    for n in dims:
        size=n*(n+1)//2;M=unpack(mag[at:at+size],n)
        d=1/np.sqrt(np.maximum(abs(np.diag(M)),1.))
        scale.extend(d[i]*d[j] for i in range(n) for j in range(i+1));at+=size
    scale=np.array(scale);ws=scale*factor;neq=len(lam)
    A=sparse.hstack([E.T@sparse.diags(rs),G.T@sparse.diags(ws)],format='csr')
    A=sparse.vstack([A,sparse.csr_matrix(np.r_[rs*h,ws*f][None,:])],format='csr')
    rhs=np.r_[sign*c,sign*(o[k]-target)]
    eqscale=1/np.maximum(np.sqrt(np.asarray(A.power(2).sum(axis=1)).ravel()),1e-30)
    A=(sparse.diags(eqscale)@A).tocsr();rhs*=eqscale
    gram=(A@A.T).tocsc()
    print(json.dumps(dict(stage='factorizing-source-adjoint',dimension=gram.shape[0],nnz=gram.nnz)),flush=True)
    lu=splu(gram+sparse.eye(gram.shape[0],format='csc')*1e-12,
            permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options={'SymmetricMode':True})
    print(json.dumps(dict(stage='source-factor-ready')),flush=True)
    offsets=np.r_[0,np.cumsum([n*(n+1)//2 for n in dims])]
    y=np.r_[lam/rs,w/ws];history=[];start=time.time();best=np.inf
    def project_cones(y):
        y=y.copy()
        for b,(n,(ii,jj)) in enumerate(zip(dims,pairs)):
            lo,hi=neq+offsets[b:b+2];fac=factor[offsets[b]:offsets[b+1]]
            M=np.zeros((n,n));M[ii,jj]=y[lo:hi]/fac;M[jj,ii]=M[ii,jj]
            ev,U=linalg.eigh(M,check_finite=False);M=(U*np.maximum(ev,0))@U.T
            y[lo:hi]=M[ii,jj]*fac
        return y
    for iteration in range(a.iterations):
        if iteration:y=project_cones(y)
        for refine in range(8):
            residual=rhs-A@y
            print(json.dumps(dict(stage='joint-original-adjoint-projection',iteration=iteration,refine=refine,
                  residual=float(np.max(abs(residual)/eqscale)))),flush=True)
            correction=A.T@lu.solve(residual)
            y+=correction
        lam=rs*y[:neq];w=ws*y[neq:]
        minimum=0.;failed=[]
        for b,n in enumerate(dims):
            lo,hi=offsets[b:b+2];v=linalg.eigvalsh(unpack(w[lo:hi],n,dual=True))[0]
            minimum=min(minimum,v)
            if v < -5e-8:failed.append(b+1)
        stationarity=float(np.max(abs(sign*c-E.T@lam-G.T@w)))
        bound=float(o[k]-(h@lam+f@w)/sign);gap=abs(bound-target)
        rec=dict(iteration=iteration,seconds=time.time()-start,stationarity=stationarity,bound=bound,gap=gap,
                 dual_minimum=minimum,failed_dual_blocks=failed)
        history.append(rec);(out/'progress.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec),flush=True)
        score=max(stationarity,gap,-minimum)
        if score<best:best=score;bestlam=lam.copy();bestw=w.copy()
        if max(stationarity,gap)<1e-9 and minimum>=-1e-9:break
    for name,values in [('lambda',bestlam),('w',bestw)]:np.savetxt(out/f'{a.direction}-{name}.txt',values,fmt='%.17g')
    shutil.copy2(a.source/f'{a.direction}-x.txt',out/f'{a.direction}-x.txt')
    shutil.copy2(a.source/'model-summary.json',out/'model-summary.json')
    result.update(accepted=False,original_coordinate_joint_dual_polish=True,raw_solver_diagnostics_are_before_refinement=True)
    (out/f'{a.direction}-solver.json').write_text(json.dumps(result,indent=2))
    (out/'history.json').write_text(json.dumps(history,indent=2))


if __name__=='__main__':main()
