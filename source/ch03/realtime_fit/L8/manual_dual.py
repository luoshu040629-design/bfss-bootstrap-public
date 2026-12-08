"""Manual conic dualization of the full affine SDP, preserving every PSD block."""
import numpy as np
from scipy import sparse,linalg
import mosek
def optimize(E,ec,objective,blocks,seconds):
 nv=E.shape[1];nr=E.shape[0]
 with mosek.Env() as env,env.Task() as task:
  task.set_Stream(mosek.streamtype.log,lambda s:print(s,end='',flush=True));task.putintparam(mosek.iparam.num_threads,2)
  task.putdouparam(mosek.dparam.optimizer_max_time,seconds);task.putdouparam(mosek.dparam.intpnt_co_tol_near_rel,1.)
  for par in ['intpnt_co_tol_pfeas','intpnt_co_tol_dfeas','intpnt_co_tol_rel_gap']:task.putdouparam(getattr(mosek.dparam,par),1e-11)
  task.appendvars(nr);task.putvarboundlist(range(nr),[mosek.boundkey.fr]*nr,[0.]*nr,[0.]*nr);task.putclist(range(nr),ec.tolist())
  task.appendcons(nv);Et=E.T.tocsr()
  for q in range(0,nv,32):
   coo=Et[q:q+32].tocoo();task.putaijlist((coo.row+q).tolist(),coo.col.tolist(),coo.data.tolist())
  task.putconboundlist(range(nv),[mosek.boundkey.fx]*nv,objective.tolist(),objective.tolist());task.appendbarvars([d for d,_,_,_,_ in blocks]);task.putobjsense(mosek.objsense.minimize)
  for k,(d,F,g,_,_) in enumerate(blocks):
   ii,jj=np.tril_indices(d);C=F.tocsc()
   for col in np.flatnonzero(np.diff(C.indptr)):
    a,b=C.indptr[col:col+2];indices=C.indices[a:b];v=C.data[a:b];sym=task.appendsparsesymmat(d,ii[indices].tolist(),jj[indices].tolist(),v.tolist());task.putbaraij(int(col),k,[sym],[1.])
   nz=np.flatnonzero(g)
   if len(nz):
    sym=task.appendsparsesymmat(d,ii[nz].tolist(),jj[nz].tolist(),g[nz].tolist());task.putbarcj(k,[sym],[1.])
  term=task.optimize();status=str(task.getsolsta(mosek.soltype.itr))
  if not task.solutiondef(mosek.soltype.itr) or 'infeas_cer' in status:return None,None,None,dict(Termination=str(term),SolverStatus=status,ManualEquivalentDual=True)
  z=-np.asarray(task.gety(mosek.soltype.itr));po=-task.getdualobj(mosek.soltype.itr);do=-task.getprimalobj(mosek.soltype.itr)
  yy=np.asarray(task.getxx(mosek.soltype.itr));stationarity=objective-E.T@yy;dual_objective=float(-ec@yy);eigs=[]
  for k,(d,F,g,_,_) in enumerate(blocks):
   packed=np.asarray(task.getbarxj(mosek.soltype.itr,k));mat=np.zeros((d,d));ri=[i for j in range(d) for i in range(j,d)];ci=[j for j in range(d) for i in range(j,d)];mat[ri,ci]=packed;mat[ci,ri]=packed
   i,j=np.tril_indices(d);dual=mat[i,j]*np.where(i==j,1.,2.);stationarity-=F.T@dual;dual_objective-=float(g@dual);eigs.append(float(linalg.eigvalsh(mat)[0]))
  info=dict(Termination=str(term),SolverStatus=status,ManualEquivalentDual=True,SolverDualStationarityResidual=float(np.max(abs(stationarity))),SolverDualMinimumEigenvalue=min(eigs),ReplayedSolverDualObjective=dual_objective,ReplayedSolverDualObjectiveDifference=abs(dual_objective-do))
  return z,po,do,info
