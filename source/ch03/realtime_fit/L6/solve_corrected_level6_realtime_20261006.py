"""Full corrected Level6 certificates, unshifted cones, original-coordinate audit."""
import argparse
import csv
import json
import os
import sys
import time
from pathlib import Path
sys.path[:0] = [r'D:\CodexRuns\bfss-level8-static\python-mosek11']
import numpy as np
from scipy import sparse, linalg
import mosek

ROOT = Path('D:/CodexRuns/bfss-realtime-ungauged-radius-20261204/L6')
def read(name):
    return json.loads((ROOT / name).read_text(encoding='utf-8-sig'))
def write(name, value):
    path = ROOT / name
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2)); tmp.replace(path)
def affine(d):
    p = np.array(d['positions'], int).reshape(-1, 2) - 1
    return sparse.csr_matrix((d['values'], (p[:,0], p[:,1])), shape=d['shape']), np.array(d['constant'])
def decode(v, n):
    m = np.zeros((n, n)); i, j = np.tril_indices(n)
    m[i, j] = v; m[j, i] = v
    return m

parser = argparse.ArgumentParser()
parser.add_argument('--times', nargs='+', type=float)
parser.add_argument('--part', choices=['real', 'imag'])
parser.add_argument('--sign', type=int, choices=[-1, 1])
args = parser.parse_args()
times = args.times or [0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0, 1.125, 1.25, 1.375, 1.5, 1.625, 1.75, 1.875]
results = read('realtime-results.json') if (ROOT / 'realtime-results.json').exists() else []
state = read('run-status.json')

for part in ([args.part] if args.part else ['real', 'imag']):
 for sign in ([args.sign] if args.sign else [1, -1]):
  data = read(f'numeric-L6-{part}-sign{sign}.json')
  eq = [affine(data[k]) for k in ['eqbase', 'eqsign', 'eqtime']]
  cached = [(b['dimension'], affine(b['base']), affine(b['inverse'])) for b in data['blocks']]
  for t in times:
   stem = f'{part}-sign{sign}-t{t}'
   if any(r['Key']==stem and r.get('Passed') for r in results):
       continue
   start = time.time()
   state.update(Stage='solving-corrected-realtime', CurrentDirection=stem,
                CompletedDirections=sum(r.get('Passed',False) for r in results), PlannedDirections=len(times)*4)
   write('run-status.json', state)
   print('START', stem, flush=True)
   A = eq[0][0]+eq[1][0]+t*eq[2][0]; c = eq[0][1]+eq[1][1]+t*eq[2][1]
   scales = np.maximum(1., np.maximum(abs(c), np.asarray(abs(A).max(axis=1).toarray()).ravel()))
   As = sparse.diags(1/scales) @ A; cs = c/scales
   u, s, vh = linalg.svd(As.toarray(), full_matrices=False)
   rank = int(np.sum(s > max(s[0],1.)*1e-12))
   R = vh[:rank]; rc = (u[:,:rank].T @ cs)/s[:rank]
   # Certify the numeric equation reduction against all rows, then audit full A.
   matrix_remainder = float(np.max(np.abs(As.toarray()-(As@R.T)@R)))
   rhs_remainder = float(np.max(np.abs(cs-(As@R.T)@rc)))
   if max(matrix_remainder, rhs_remainder)>1e-10:
       raise ValueError(('unverified equality reduction', stem, matrix_remainder, rhs_remainder))
   blocks = [(d, B+I/t, b+i/t) for d,(B,b),(I,i) in cached]
   def audit(x):
       x = x.copy()
       for _ in range(3):
           x -= R.T @ (R@x+rc)
       residual = float(np.max(np.abs(A@x+c)))
       eigs = [float(linalg.eigvalsh(decode(B@x+b,d))[0]) for d,B,b in blocks]
       passed = np.isfinite(x).all() and residual<=1e-8 and min(eigs)>-1e-7
       return x, dict(Passed=bool(passed), OriginalEqualityResidual=residual,
                     MaximumPSDViolation=max(0.,-min(eigs)), OriginalMinimumEigenvalues=eigs,
                     Bound=float(sign*x[data['ell']-1]/9))
   candidates=[]; attempts=[]
   for form in ['dual','primal']:
    with mosek.Env() as env, env.Task(0,0) as task:
     task.putintparam(mosek.iparam.num_threads,2)
     task.putintparam(mosek.iparam.intpnt_solve_form,getattr(mosek.solveform,form))
     task.putdouparam(mosek.dparam.optimizer_max_time,180.)
     for par in ['intpnt_co_tol_pfeas','intpnt_co_tol_dfeas','intpnt_co_tol_rel_gap']:
         task.putdouparam(getattr(mosek.dparam,par),1e-11)
     task.appendvars(data['n'])
     task.putvarboundlist(range(data['n']),[mosek.boundkey.fr]*data['n'],[0.]*data['n'],[0.]*data['n'])
     ell=data['ell']-1;task.putcj(ell,-1.);task.putobjsense(mosek.objsense.minimize)
     task.appendcons(rank+sum(len(b) for _,_,b in blocks));task.appendbarvars([d for d,_,_ in blocks])
     for q in range(rank):
         nz=np.flatnonzero(R[q]);task.putarow(q,nz.tolist(),R[q,nz].tolist())
         task.putconbound(q,mosek.boundkey.fx,float(-rc[q]),float(-rc[q]))
     offset=rank
     for k,(d,B,b) in enumerate(blocks):
         scale=max(1.,np.max(abs(b)),np.max(abs(B.data)) if B.nnz else 0.)
         Bs=B/scale;bc=b/scale;ii,jj=np.tril_indices(d)
         for q in range(len(b)):
             row=Bs.getrow(q);task.putarow(offset+q,row.indices.tolist(),row.data.tolist())
             sym=task.appendsparsesymmat(d,[int(ii[q])],[int(jj[q])],[-1. if ii[q]==jj[q] else -.5])
             task.putbaraij(offset+q,k,[sym],[1.])
             task.putconbound(offset+q,mosek.boundkey.fx,float(-bc[q]),float(-bc[q]))
         offset+=len(b)
     term=task.optimize();status=str(task.getsolsta(mosek.soltype.itr))
     raw=np.array(task.getxx(mosek.soltype.itr));objp=task.getprimalobj(mosek.soltype.itr);objd=task.getdualobj(mosek.soltype.itr)
     x,check=audit(raw);gap=float(abs(objp-objd)/9)
     initial=float(raw[ell]);optimality=status=='solsta.optimal' and gap<=1e-7 and abs(x[ell]-raw[ell])/9<=1e-8
     meta=dict(Form=form,SolverStatus=status,Termination=str(term),OptimizationObjectiveGapPerDirection=gap,
               OptimizationQualified=bool(optimality),FeasibilityBackoff=0.,**check)
     attempts.append({k:v for k,v in meta.items() if k!='OriginalMinimumEigenvalues'})
     if check['Passed']:candidates.append((x,meta))
     # Recover auditable certificates by easing the objective, never the PSD cone.
     if not check['Passed']:
      task.putcj(ell,0.)
      for slack in [1e-6,1e-5,1e-4,1e-3,5e-3,2e-2]:
       target=initial-9*slack;task.putvarbound(ell,mosek.boundkey.fx,target,target)
       term=task.optimize();status2=str(task.getsolsta(mosek.soltype.itr))
       x,check=audit(np.array(task.getxx(mosek.soltype.itr)))
       meta=dict(Form=form,SolverStatus=status2,Termination=str(term),OptimizationObjectiveGapPerDirection=gap,
                 OptimizationQualified=False,FeasibilityBackoff=slack,**check)
       attempts.append({k:v for k,v in meta.items() if k!='OriginalMinimumEigenvalues'})
       if check['Passed']:
           candidates.append((x,meta));break
    if candidates:
        break
   if not candidates:
       result=dict(Key=stem,Time=t,Component=part,Sign=sign,Passed=False,Attempts=attempts)
   else:
       x,best=max(candidates,key=lambda q:sign*q[1]['Bound'])
       np.savez_compressed(ROOT/(stem+'-certificate.npz'),values=x)
       write('replay-rt-'+stem+'.json',dict(part=part,sign=sign,time=t,values=x.tolist()))
       result=dict(Key=stem,Time=t,Component=part,Sign=sign,**best,Attempts=attempts)
   result.update(Seconds=time.time()-start,EqualityRank=rank,Variables=data['n'],PSDCount=len(blocks),
                 EquationReductionMatrixResidual=matrix_remainder,EquationReductionRHSResidual=rhs_remainder)
   results=[r for r in results if r['Key']!=stem]+[result]
   write('realtime-results.json',results)
   state.update(CompletedDirections=sum(r.get('Passed',False) for r in results),LastResult={k:v for k,v in result.items() if k not in ['Attempts','OriginalMinimumEigenvalues']})
   write('run-status.json',state)
   print(json.dumps({k:v for k,v in result.items() if k not in ['Attempts','OriginalMinimumEigenvalues']}),flush=True)
state.update(Stage='native-realtime-audit-complete',CompletedDirections=sum(r.get('Passed',False) for r in results))
write('run-status.json',state)
if not all(r['Passed'] for r in results):raise SystemExit(2)
