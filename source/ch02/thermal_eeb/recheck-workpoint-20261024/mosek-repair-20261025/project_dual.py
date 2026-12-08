"""Douglas--Rachford feasibility repair of a conservative dual certificate.

This searches only certificates for the original cones. It does not establish
an optimal primal-dual pair. Original-source replay is always required.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import argparse,json,sys,time
HERE=Path(__file__).resolve().parent;WORK=HERE.parent;ROOT=WORK.parent
sys.path[:0]=[str(ROOT),str(ROOT/'gmp-full-20261020/multicore/hpc'),'D:/CodexRuns/bfss-level8-static/numeric-audit-deps']
import numpy as np
from scipy import sparse,linalg
from scipy.sparse.linalg import splu
from objective_spec import OBJECTIVE_ROWS


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--channels',type=int,choices=[51,139],required=True)
    p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--target',type=float,required=True)
    p.add_argument('--objective',choices=list(OBJECTIVE_ROWS),default='bosonic')
    p.add_argument('--direction',choices=['lower','upper'],default='lower')
    p.add_argument('--iterations',type=int,default=2000)
    p.add_argument('--base',type=Path,help='Prepared matrices for a different temperature/radius')
    a=p.parse_args();out=a.output;out.mkdir(parents=True,exist_ok=True)
    base=a.base if a.base else (WORK/'fermion-within8-20261025' if a.channels==51 else WORK)
    G=sparse.load_npz(base/'G.npz');O=sparse.load_npz(base/'O.npz')
    O=sparse.vstack([O,O[1]+O[2]],format='csr');arr=np.load(base/'arrays.npz')
    f=arr['f'];o=np.r_[arr['o'],arr['o'][1]+arr['o'][2]]
    method=json.loads((a.seed/'candidate-method.json').read_text())
    independent=np.array(method['independent_columns'])
    transforms=np.load(a.seed/'search-transforms.npz')
    selected=transforms['selected'];scale=transforms['entry_scale'];dims=transforms['dimensions']
    # Seed must be an original solve, without appended redundant cuts.
    assert sum(n*(n+1)//2 for n in dims)==len(selected)
    pairs=[np.tril_indices(n) for n in dims]
    factor=np.concatenate([np.where(i==j,1.,np.sqrt(2.)) for i,j in pairs])
    Gs=(sparse.diags(scale*factor)@G[selected][:,independent]).tocsr()
    fs=f[selected]*scale*factor
    A=sparse.vstack([Gs.T,sparse.csr_matrix(fs[None,:])],format='csr')
    c=O[OBJECTIVE_ROWS[a.objective]].toarray().ravel();sign=1 if a.direction=='lower' else -1
    b=np.r_[sign*c[independent],sign*(o[OBJECTIVE_ROWS[a.objective]]-a.target)]
    rownorm=np.sqrt(np.asarray(A.power(2).sum(axis=1)).ravel())
    rs=1/np.maximum(rownorm,1e-30);A=(sparse.diags(rs)@A).tocsr();b=b*rs
    print(json.dumps(dict(stage='factorizing-affine-projector',rows=A.shape[0],columns=A.shape[1],nnz=A.nnz)),flush=True)
    gram=(A@A.T).tocsc();lu=splu(gram)
    def affine(y):
        residual=b-A@y
        sol=lu.solve(residual)
        for _ in range(2):sol+=lu.solve(residual-gram@sol)
        return y+A.T@sol
    offsets=np.r_[0,np.cumsum([n*(n+1)//2 for n in dims])]
    def cone(y):
        result=np.empty_like(y);minimum=0.
        for k,(n,(ii,jj)) in enumerate(zip(dims,pairs)):
            lo,hi=offsets[k:k+2];fac=factor[lo:hi]
            M=np.zeros((n,n));M[ii,jj]=y[lo:hi]/fac;M[jj,ii]=M[ii,jj]
            ev,U=linalg.eigh(M,check_finite=False);minimum=min(minimum,ev[0])
            M=(U*np.maximum(ev,0))@U.T
            result[lo:hi]=M[ii,jj]*fac
        return result,minimum
    w=np.loadtxt(a.seed/f'{a.direction}-w.txt')
    y=w[selected]/(scale*factor)
    history=[];start=time.time();best=np.inf
    for iteration in range(a.iterations+1):
        yp,min_before=cone(y)
        ya=affine(2*yp-y)
        residual=float(np.max(abs(A@yp-b)/rs))
        if residual<best:
            best=residual;bestp=yp.copy()
        if iteration%50==0 or best<1e-10:
            w0=np.zeros(len(f));w0[selected]=scale*factor*yp
            record=dict(iteration=iteration,seconds=time.time()-start,affine_residual=residual,best_residual=best,
                        original_reduced_stationarity=float(np.max(abs(sign*c-G.T@w0))),
                        bound=float(o[OBJECTIVE_ROWS[a.objective]]-f@w0/sign),before_projection_min=min_before)
            history.append(record);(out/'progress.json').write_text(json.dumps(record,indent=2));print(json.dumps(record),flush=True)
        if best<1e-10:break
        y+=ya-yp
    # Finish on the affine subspace and inspect the PSD change separately.
    polished=affine(bestp)
    w0=np.zeros(len(f));w0[selected]=scale*factor*polished
    np.savetxt(out/f'{a.direction}-psd-projected-w.txt',np.bincount(selected,weights=scale*factor*bestp,minlength=len(f)),fmt='%.17g')
    np.savetxt(out/f'{a.direction}-w.txt',w0,fmt='%.17g')
    # Primal remains the seed; this is explicitly a one-sided certificate search.
    for name in ['x','lambda']:
        (out/f'{a.direction}-{name}.txt').write_bytes((a.seed/f'{a.direction}-{name}.txt').read_bytes())
    result=json.loads((a.seed/f'{a.direction}-solver.json').read_text())
    result.update(accepted=False,dual_projection=True,conservative_target=a.target,full_optimality_claimed=False,
                  projection_iterations=iteration,best_projection_residual=best,
                  reduced_stationarity=float(np.max(abs(sign*c-G.T@w0))),
                  objective_dual=float(o[OBJECTIVE_ROWS[a.objective]]-f@w0/sign))
    result[a.objective+'_dual']=result['objective_dual']
    result['seed_solver_diagnostics_are_before_projection']=True
    result['final_affine_projection_change']=float(np.max(abs(polished-bestp)))
    result['gap']=abs(result['objective_dual']-result['objective_primal'])
    (out/f'{a.direction}-solver.json').write_text(json.dumps(result,indent=2))
    (out/'history.json').write_text(json.dumps(history,indent=2))
    print(json.dumps(result),flush=True)


if __name__=='__main__':main()
