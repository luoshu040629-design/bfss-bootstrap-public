"""Repair an incumbent's PSD violations while preserving its objective.

Rayleigh cuts are necessary consequences of the original matrices. A small
QP determines a correction; every cone is then checked again. No candidate
is accepted here and no source coefficient or audit tolerance is changed.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import sys,argparse,json,time,shutil
HERE=Path(__file__).resolve().parent;WORK=HERE.parent;ROOT=WORK.parent
sys.path[:0]=[str(ROOT),str(ROOT/'gmp-full-20261020/multicore/hpc'),'D:/CodexRuns/bfss-level8-static/numeric-audit-deps']
import numpy as np
from scipy import sparse,linalg,optimize
import mosek
from thermal_model import unpack
from objective_spec import OBJECTIVE_ROWS


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--channels',type=int,choices=[51,139],required=True)
    p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--objective',choices=list(OBJECTIVE_ROWS),default='bosonic')
    p.add_argument('--direction',choices=['lower','upper'],default='lower')
    p.add_argument('--rounds',type=int,default=30)
    p.add_argument('--balanced',action='store_true')
    p.add_argument('--relative-aux',type=float,default=0.)
    p.add_argument('--base',type=Path,help='Prepared matrices for a different temperature/radius')
    a=p.parse_args();out=a.output;out.mkdir(parents=True,exist_ok=True)
    base=a.base if a.base else (WORK/'fermion-within8-20261025' if a.channels==51 else WORK)
    G=sparse.load_npz(base/'G.npz');O=sparse.load_npz(base/'O.npz');O=sparse.vstack([O,O[1]+O[2]],format='csr')
    f=np.load(base/'arrays.npz')['f'];o=np.load(base/'arrays.npz')['o'];o=np.r_[o,o[1]+o[2]]
    method=json.loads((a.seed/'candidate-method.json').read_text());cols=np.array(method['independent_columns'])
    tr=np.load(a.seed/'search-transforms.npz');cs=tr['coordinate_scale']
    z0=np.loadtxt(a.seed/f'{a.direction}-x.txt');z=z0.copy()
    if a.relative_aux:cs=np.maximum(cs,abs(z0[cols])*a.relative_aux)
    c=O[OBJECTIVE_ROWS[a.objective]].toarray().ravel();cn=c[cols]*cs;cn/=np.linalg.norm(cn)
    H=(G[:,cols]@sparse.diags(cs)).tocsr()
    dims=[r['dimension'] for r in json.loads((base/'inspection.json').read_text())['blocks']]
    offsets=np.r_[0,np.cumsum([n*(n+1)//2 for n in dims])]
    rows=[];targets=[];history=[];best=np.inf;bestz=z.copy();best_iteration=0
    start=time.time()
    for iteration in range(a.rounds):
        vals=f+G@z;bad=[]
        for b,n in enumerate(dims):
            lo,hi=offsets[b:b+2];M=unpack(vals[lo:hi],n)
            if a.balanced:
                diagonal=1/np.sqrt(np.maximum(abs(np.diag(M)),1e-8))
                ev,U=linalg.eigh(diagonal[:,None]*M*diagonal[None,:])
                U=diagonal[:,None]*U;U/=np.linalg.norm(U,axis=0)[None,:]
                choices=np.flatnonzero(ev < -1e-14)
            else:
                ev,U=linalg.eigh(M);choices=np.flatnonzero(ev < -1e-8)
            added=0
            for k in choices:
                v=U[:,k];weights=np.array([v[i]*v[j]*(1 if i==j else 2) for i in range(n) for j in range(i+1)])
                rayleigh=float(np.dot(weights.astype(np.longdouble),vals[lo:hi].astype(np.longdouble)))
                if rayleigh>=-1e-8:continue
                q=np.asarray(weights@H[lo:hi]).ravel();q-=cn*(q@cn)
                norm=np.linalg.norm(q)
                if norm<1e-14:continue
                value0=float(weights@(f[lo:hi]+G[lo:hi]@z0))
                rows.append(q/norm);targets.append(-value0/norm)
                bad.append((b+1,rayleigh));added+=1
                if added>=4:break
        rec=dict(iteration=iteration,seconds=time.time()-start,cuts=len(rows),bad=bad,
                 objective=float(o[OBJECTIVE_ROWS[a.objective]]+c@z),objective_change=float(c@(z-z0)),
                 max_coordinate_change=float(np.max(abs(z-z0))))
        history.append(rec);(out/'progress.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec),flush=True)
        merit=max([-value for _,value in bad],default=0.)
        if merit<best:best=merit;bestz=z.copy();best_iteration=iteration
        if not bad:break
        Q=np.array(rows);rhs=np.array(targets);scale=max(np.max(abs(rhs)),1e-30)
        bb=rhs/scale
        with mosek.Env() as env,env.Task() as task:
            task.appendvars(Q.shape[1]);task.appendcons(Q.shape[0])
            task.putvarboundsliceconst(0,Q.shape[1],mosek.boundkey.fr,0.,0.)
            task.putconboundlist(list(range(len(bb))),[mosek.boundkey.lo]*len(bb),bb.tolist(),[0.]*len(bb))
            qr,qc=np.nonzero(Q)
            task.putaijlist(qr.tolist(),qc.tolist(),Q[qr,qc].tolist())
            ids=list(range(Q.shape[1]));task.putqobj(ids,ids,[1.]*len(ids))
            task.putintparam(mosek.iparam.num_threads,2)
            for parameter in (mosek.dparam.intpnt_co_tol_pfeas,mosek.dparam.intpnt_co_tol_dfeas,mosek.dparam.intpnt_co_tol_rel_gap):
                task.putdouparam(parameter,1e-10)
            task.optimize();sta=str(task.getsolsta(mosek.soltype.itr))
            if 'infeas' in sta or not task.solutiondef(mosek.soltype.itr):
                print(json.dumps(dict(qp_status=sta,iteration=iteration)),flush=True);break
            delta=scale*np.array(task.getxx(mosek.soltype.itr))
        delta-=cn*(delta@cn)
        z=z0.copy();z[cols]+=cs*delta
    z=bestz
    np.savetxt(out/f'{a.direction}-x.txt',z,fmt='%.17g')
    for name in ['w','lambda']:
        shutil.copy2(a.seed/f'{a.direction}-{name}.txt',out/f'{a.direction}-{name}.txt')
    result=json.loads((a.seed/f'{a.direction}-solver.json').read_text())
    result.update(accepted=False,primal_psd_repair=True,objective_primal=float(o[OBJECTIVE_ROWS[a.objective]]+c@z),
                  maximum_coordinate=float(np.max(abs(z))),full_original_audit_required=True,
                  best_repair_iteration=best_iteration,best_reduced_psd_violation=best)
    result[a.objective+'_primal']=result['objective_primal']
    result['gap']=abs(result['objective_dual']-result['objective_primal'])
    (out/f'{a.direction}-solver.json').write_text(json.dumps(result,indent=2));(out/'history.json').write_text(json.dumps(history,indent=2))


if __name__=='__main__':main()
