"""Floating block SVD with orthonormal free coordinates and every-row map audit."""
import sys,json,time
from pathlib import Path
sys.path[:0]=[r'D:\CodexRuns\bfss-level8-static\python-deps']
import numpy as np
from scipy import sparse,linalg
from scipy.sparse.csgraph import connected_components
root=Path(__file__).resolve().parent
eq=json.loads((root/'equalities-L8.json').read_text(encoding='utf-8-sig'));pos=np.asarray(eq['positions'])-1
A=sparse.csr_matrix((eq['values'],(pos[:,0],pos[:,1])),shape=eq['shape']);b=np.asarray(eq['b']);m,n=A.shape
_,labels=connected_components(sparse.bmat([[None,A.astype(bool)],[A.T.astype(bool),None]],format='csr'),directed=False)
c=np.zeros(n);pi=[];pj=[];pv=[];nf=0;checks=[]
for k in np.unique(labels[m:]):
 rows=np.flatnonzero(labels[:m]==k);cols=np.flatnonzero(labels[m:]==k)
 if len(rows):
  start=time.time();mat=A[rows][:,cols].toarray();rhs=b[rows]
  scale=np.maximum(1.,np.maximum(abs(mat).max(axis=1),abs(rhs)));ms=mat/scale[:,None];bs=rhs/scale
  u,s,vh=linalg.svd(ms,full_matrices=(len(rows)<len(cols)))
  rank=int(np.sum(s>max(s[0],1.)*1e-11))
  origin=vh[:rank].T@((u[:,:rank].T@bs)/s[:rank]);P=vh[rank:].T
  c[cols]=origin;rr=mat@P;rc=mat@origin-rhs
  check=dict(Block=int(k),Rows=len(rows),Columns=len(cols),Rank=rank,
             MaximumRawMapResidual=float(np.max(abs(rr),initial=0)),MaximumOriginResidual=float(np.max(abs(rc),initial=0)),Seconds=time.time()-start)
  checks.append(check)
  if len(cols)>20:print(json.dumps(check),flush=True)
 else:P=np.eye(len(cols))
 coo=sparse.coo_matrix(P);pi.extend(cols[coo.row]);pj.extend(nf+coo.col);pv.extend(coo.data);nf+=P.shape[1]
P=sparse.csr_matrix((pv,(pi,pj)),shape=(n,nf));sparse.save_npz(root/'static-affine-projection.npz',P)
np.savez_compressed(root/'nested-affine-reduction.npz',constant=c,projection=P.toarray())
rules=[]
for i in range(n):
 row=P.getrow(i);rules.append(dict(index=i+1,constant=float(c[i]),free=(row.indices+1).tolist(),coefficients=row.data.tolist()))
(root/'orthonormal-reduction-L8.json').write_text(json.dumps(dict(rules=rules,free_count=nf,checks=checks),separators=(',',':')))
print('ORTHONORMAL_REDUCED',nf,flush=True)
