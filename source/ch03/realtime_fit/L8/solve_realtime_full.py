"""Full-variable Level8 optimization with all cones and native original-map audit."""
import argparse,json,sys,time
from pathlib import Path
sys.path[:0]=[r'D:\CodexRuns\bfss-level8-static\python-mosek11']
import numpy as np
from scipy import sparse,linalg
import mosek
root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--part',choices=['real','imag'],required=True);ap.add_argument('--sign',type=int,choices=[1,-1],required=True);ap.add_argument('--time',type=float,required=True);ap.add_argument('--seconds',type=float,default=600);ap.add_argument('--form',choices=['primal','dual','free'],default='free');ap.add_argument('--backoff',type=float,default=0);ap.add_argument('--fixed-ell',type=float);args=ap.parse_args()
def read(name):return json.loads((root/name).read_text(encoding='utf-8-sig'))
def write(name,value):
 p=root/name;t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(value,indent=2));t.replace(p)
def affine(d):
 p=np.asarray(d['positions'],int).reshape(-1,2)-1
 return sparse.csr_matrix((d['values'],(p[:,0],p[:,1])),shape=d['shape']),np.asarray(d['constant'])
stem=f'{args.part}-sign{args.sign}-t{args.time}';start=time.time()
if (root/"compact-model.npz").exists():
 from compact import load_model
 n,ell,A,c,original=load_model(root,args.part,args.sign,args.time)
else:
 data=read(f'numeric-L8-{args.part}-sign{args.sign}.json');n=data['n'];ell=data['ell']-1
 eq=[affine(data[k]) for k in ['eqbase','eqsign','eqtime']];A=eq[0][0]+eq[1][0]+args.time*eq[2][0];c=eq[0][1]+eq[1][1]+args.time*eq[2][1]
 original=[]
 for b in data['blocks']:
  B,bc=affine(b['base']);I,ic=affine(b['inverse']);original.append((b['dimension'],B+I/args.time,bc+ic/args.time))
# Remove only bit-identical proportional equation rows, retaining all original
# maps for final replay. No singular-value row truncation is used here.
seen={};rows=[]
if (root/f"terminal-lift-{args.part}.npz").exists():
 rows=range(A.shape[0])
else:
 for q in range(A.shape[0]):
  row=A.getrow(q);row.eliminate_zeros()
  if not row.nnz:
   if c[q]!=0:raise ValueError(('constant equality',q,c[q]))
   continue
  f=row.data[0];key=(tuple(row.indices),tuple(row.data/f),float(c[q]/f))
  if key not in seen:seen[key]=q;rows.append(q)
origin=np.zeros(n);terminal_used=(root/f'terminal-lift-{args.part}.npz').exists()
if terminal_used:
 lift=sparse.load_npz(root/f'terminal-lift-{args.part}.npz');origin=np.load(root/f'terminal-origin-{args.part}.npz')['values'].copy()
 if args.sign==-1:
  endpoint=read('variable-names-L8.json').index('bfssFullEnd$3' if args.part=='real' else 'bfssFullEnd$4');origin[endpoint]*=-1
 nf=read('static-size.json')['free'];first=A.shape[0]-nf-1;E=A[first:];ec=(A@origin+c)[first:]
else:
 E=A[rows];ec=c[rows]
 lift=sparse.load_npz(root/'global-null-lift.npz') if (root/'global-null-lift.npz').exists() else sparse.eye(n,format='csr')
metric=read('fixed-metrics.json')['Blocks'] if (root/'fixed-metrics.json').exists() else [[1.]*d for d,_,_ in original]
transformed=[]
for (d,B,b),g in zip(original,metric):
 i,j=np.tril_indices(d);weights=np.sqrt(np.asarray(g)[i]*np.asarray(g)[j]);transformed.append((d,sparse.diags(weights)@B,weights*(B@origin+b)))
El=E@lift;norm=np.sqrt(np.asarray(El.power(2).sum(axis=0)).ravel()+sum(np.asarray((B@lift).power(2).sum(axis=0)).ravel() for _,B,_ in transformed));objective=np.zeros(n);objective[ell]=-1/9;norm+=np.asarray(objective@lift).ravel()**2
free=np.flatnonzero(norm>0);scale=1/np.maximum(norm[free],1e-12);D=lift[:,free]@sparse.diags(scale);objective=np.asarray(objective@D).ravel()
ell_row=D.getrow(ell);assert ell_row.nnz==1;ell_col=int(ell_row.indices[0]);ell_scale=float(ell_row.data[0])
E=E@D;rs=np.sqrt(np.asarray(E.power(2).sum(axis=1)).ravel()+ec**2);rs=np.where(rs>0,rs,1.);E=sparse.diags(1/rs)@E;ec=ec/rs
equation_reduction=None
if terminal_used:
 dense=E.toarray();u,s,vh=linalg.svd(dense,full_matrices=False);rank=int(np.sum(s>max(1.,s[0])*1e-14));R=vh[:rank];rc=(u[:,:rank].T@ec)/s[:rank]
 matrix_error=float(np.max(abs(dense-(dense@R.T)@R)));rhs_error=float(np.max(abs(ec-(dense@R.T)@rc)))
 if max(matrix_error,rhs_error)>1e-10:raise RuntimeError(('unverified all-row equation map',matrix_error,rhs_error))
 equation_reduction=dict(OriginalStaticRows=dense.shape[0],IndependentRows=rank,MaximumScaledMatrixResidual=matrix_error,MaximumScaledRHSResidual=rhs_error)
 _,_,perm=linalg.qr(u[:,:rank].T,mode='economic',pivoting=True)
 keep=perm[:rank]; omit=perm[rank:]
 rowerr=0.; consterr=0.
 if len(omit):
  combination=linalg.solve(u[keep,:rank].T,u[omit,:rank].T).T
  rowerr=float(np.max(abs(dense[omit]-combination@dense[keep])))
  consterr=float(np.max(abs(ec[omit]-combination@ec[keep])))
 if max(rowerr,consterr)<=1e-10:
  E=E[keep].tocsr();ec=ec[keep];equation_reduction.update(Basis='original independent rows',AllRowCoefficientError=rowerr,AllRowConstantError=consterr)
 else:
  E=sparse.csr_matrix(R);ec=rc
 del dense,u,s,vh,R
info=dict(Key=stem,Time=args.time,Component=args.part,Sign=args.sign,OriginalVariables=n,OptimizationVariables=len(free),OriginalEqualityRows=A.shape[0],ExplicitEqualityRows=len(rows),OriginalPSDCones=len(original),CompleteLevel8EEB=True,CompleteLevel8Dynamics=True,RetainedCorrectedLevel6=True,PositiveMarginRequired=False,ExactRationalElimination=False,RemovedNearzeroCoefficients=0,RestrictedCertificateSearch=False,Level6Projection=False,FullSDPOptimalityCertified=False)
info.update(FixedInvertibleDiagonalCongruence=True,RemovedGlobalNullCoordinates=0 if terminal_used else n-lift.shape[1],TerminalConstraintsEliminated=terminal_used,EquationReduction=equation_reduction,ExplicitEqualityRows=E.shape[0],UniversalCauchyAffineCoordinateOrigin=terminal_used)
write(stem+'-status.json',dict(Stage='full-free-variable-solve',**info));print('MODEL',json.dumps(info),flush=True)
with mosek.Env() as env,env.Task() as task:
 task.set_Stream(mosek.streamtype.log,lambda s:print(s,end='',flush=True));task.putintparam(mosek.iparam.num_threads,2);task.putintparam(mosek.iparam.intpnt_solve_form,getattr(mosek.solveform,args.form))
 task.putdouparam(mosek.dparam.optimizer_max_time,args.seconds);task.putdouparam(mosek.dparam.intpnt_co_tol_near_rel,1.)
 for par in ['intpnt_co_tol_pfeas','intpnt_co_tol_dfeas','intpnt_co_tol_rel_gap']:task.putdouparam(getattr(mosek.dparam,par),1e-11)
 nv=len(free);task.appendvars(nv);task.putvarboundlist(range(nv),[mosek.boundkey.fr]*nv,[0.]*nv,[0.]*nv);task.putclist(range(nv),objective.tolist());task.putobjsense(mosek.objsense.minimize)
 if args.fixed_ell is not None:
  task.putvarbound(ell_col,mosek.boundkey.fx,(args.fixed_ell-origin[ell])/ell_scale,(args.fixed_ell-origin[ell])/ell_scale);task.putclist(range(nv),[0.]*nv);info['FixedEll']=args.fixed_ell
 task.appendcons(E.shape[0])
 for q in range(0,E.shape[0],32):
  coo=E[q:q+32].tocoo();task.putaijlist((coo.row+q).tolist(),coo.col.tolist(),coo.data.tolist())
 task.putconboundlist(range(E.shape[0]),[mosek.boundkey.fx]*E.shape[0],(-ec).tolist(),(-ec).tolist())
 task.appendafes(sum(d*(d+1)//2 for d,_,_ in original));offset=0;solver_blocks=[]
 for d,B,b in transformed:
  F=B@D;s=max(1.,np.max(abs(F.data),initial=0),np.max(abs(b)));F=F/s;g=b/s;ii,jj=np.tril_indices(d);lookup={(int(i),int(j)):k for k,(i,j) in enumerate(zip(ii,jj))}
  ids=np.asarray([lookup[i,j] for j in range(d) for i in range(j,d)]);factors=np.asarray([1. if i==j else np.sqrt(2.) for j in range(d) for i in range(j,d)])
  coo=(sparse.diags(factors)@F[ids]).tocoo();task.putafefentrylist((offset+coo.row).tolist(),coo.col.tolist(),coo.data.tolist());task.putafegslice(offset,offset+len(ids),(g[ids]*factors).tolist());task.appendacc(task.appendsvecpsdconedomain(len(ids)),list(range(offset,offset+len(ids))),None);offset+=len(ids)
  solver_blocks.append((d,F,g,ids,factors))
 term=task.optimize();status=str(task.getsolsta(mosek.soltype.itr));info.update(Termination=str(term),SolverStatus=status)
 if not task.solutiondef(mosek.soltype.itr) or 'infeas_cer' in status:
  info.update(Passed=False,Seconds=time.time()-start);write(stem+'-result.json',info);print('RESULT',json.dumps(info),flush=True);raise SystemExit(2)
 z=np.asarray(task.getxx(mosek.soltype.itr));po=task.getprimalobj(mosek.soltype.itr);do=task.getdualobj(mosek.soltype.itr);values=origin+D@z
 if args.fixed_ell is None:
  eqdual=np.asarray(task.gety(mosek.soltype.itr));stationarity=objective-E.T@eqdual;dual_objective=float(-ec@eqdual);dual_eigs=[]
  for k,(d,F,g,ids,factors) in enumerate(solver_blocks):
   accdual=np.asarray(task.getaccdoty(mosek.soltype.itr,k));stationarity-=F[ids].T@(factors*accdual);dual_objective-=float(g[ids]@(factors*accdual))
   mat=np.zeros((d,d));ri=[i for j in range(d) for i in range(j,d)];ci=[j for j in range(d) for i in range(j,d)];mat[ri,ci]=accdual/factors;mat[ci,ri]=mat[ri,ci];dual_eigs.append(float(linalg.eigvalsh(mat)[0]))
  info.update(SolverDualStationarityResidual=float(np.max(abs(stationarity/scale))),SolverDualMinimumEigenvalue=min(dual_eigs),ReplayedSolverDualObjective=dual_objective,ReplayedSolverDualObjectiveDifference=abs(dual_objective-do))
 if args.backoff:
  target=values[ell]-9*args.backoff;task.putvarbound(ell_col,mosek.boundkey.fx,(target-origin[ell])/ell_scale,(target-origin[ell])/ell_scale);task.putclist(range(nv),[0.]*nv);term=task.optimize();status=str(task.getsolsta(mosek.soltype.itr));values=origin+D@np.asarray(task.getxx(mosek.soltype.itr));info.update(FeasibilityBackoff=args.backoff,SolverStatus=status)
eigs=[]
for d,B,b in original:
 mat=np.zeros((d,d));i,j=np.tril_indices(d);mat[i,j]=B@values+b;mat[j,i]=mat[i,j];eigs.append(float(linalg.eigvalsh(mat)[0]))
res=float(np.max(abs(A@values+c)));violation=max(0.,-min(eigs));passed=np.isfinite(values).all() and res<=1e-8 and violation<1e-7
qualified=status=='solsta.optimal' and abs(po-do)<=1e-7 and not args.backoff and args.fixed_ell is None and info.get('SolverDualStationarityResidual',float('inf'))<=1e-7 and info.get('SolverDualMinimumEigenvalue',float('-inf'))>=-1e-7 and info.get('ReplayedSolverDualObjectiveDifference',float('inf'))<=1e-7
info.update(Passed=bool(passed),OriginalEqualityResidual=res,MaximumPSDViolation=violation,OriginalMinimumEigenvalues=eigs,Bound=float(args.sign*values[ell]/9),SolverObjectiveGap=abs(po-do),OptimizationQualified=bool(qualified),Seconds=time.time()-start)
np.savez_compressed(root/(stem+'-certificate.npz'),values=values);write(stem+'-result.json',info);write(stem+'-status.json',dict(Stage='full-free-variable-result',**info));print('RESULT',json.dumps({k:v for k,v in info.items() if k!='OriginalMinimumEigenvalues'}),flush=True)
if not passed:raise SystemExit(2)
