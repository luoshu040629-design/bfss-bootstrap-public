"""Floating connected-component endpoint elimination with all-row replay."""
import json,sys,time
from pathlib import Path
sys.path[:0]=[r'D:\CodexRuns\bfss-level8-static\python-mosek11']
import numpy as np
from scipy import sparse,linalg
from scipy.sparse.csgraph import connected_components
root=Path(__file__).resolve().parent
def read(name):return json.loads((root/name).read_text(encoding='utf-8-sig'))
def affine(d):
 p=np.asarray(d['positions'],int).reshape(-1,2)-1
 return sparse.csr_matrix((d['values'],(p[:,0],p[:,1])),shape=d['shape']),np.asarray(d['constant'])
nf=np.load(root/'nested-affine-reduction.npz')['projection'].shape[1]
for part in ['real','imag']:
 data=read(f'numeric-L8-{part}-sign1.json');A,c=affine(data['eqbase']);S,sc=affine(data['eqsign']);m=A.shape[0]-nf-1;A=A[:m];c=c[:m]+sc[:m];n=data['n'];names=read('variable-names-L8.json');vp={s:i for i,s in enumerate(names)}
 origin=np.zeros(n);origin[vp['bfssFullEnd$1']]=origin[vp['bfssFullEnd$2']]=.5;origin[vp['bfssFullEnd$3' if part=='real' else 'bfssFullEnd$4']]=.5;origin[data['ell']-1]=-9*data['x2']
 residual=float(np.max(abs(A@origin+c),initial=0));assert residual<=1e-12
 _,labels=connected_components(sparse.bmat([[None,A.astype(bool)],[A.T.astype(bool),None]],format='csr'),directed=False)
 ii=[];jj=[];vv=[];counter=0;checks=[]
 for k in np.unique(labels[m:]):
  rows=np.flatnonzero(labels[:m]==k);cols=np.flatnonzero(labels[m:]==k)
  if len(rows):
   a=A[rows][:,cols].toarray();rs=np.maximum(1.,abs(a).max(axis=1));u,s,vh=linalg.svd(a/rs[:,None],full_matrices=(len(rows)<len(cols)));rank=int(np.sum(s>max(1.,s[0])*1e-12));Q=vh[rank:].T
   err=float(np.max(abs(a@Q),initial=0));assert err<=1e-10,(part,k,err)
   checks.append(dict(Rows=len(rows),Columns=len(cols),Rank=rank,OriginalMapResidual=err))
  else:Q=np.eye(len(cols))
  coo=sparse.coo_matrix(Q);ii.extend(cols[coo.row]);jj.extend(counter+coo.col);vv.extend(coo.data);counter+=Q.shape[1]
 lift=sparse.csr_matrix((vv,(ii,jj)),shape=(n,counter));sparse.save_npz(root/f'terminal-lift-{part}.npz',lift);np.savez_compressed(root/f'terminal-origin-{part}.npz',values=origin)
 proof=dict(Component=part,OriginalVariables=n,FreeVariables=counter,TerminalRows=m,OriginalOriginResidual=residual,MaximumOriginalMapResidual=max(c['OriginalMapResidual'] for c in checks),ExactRationalElimination=False,AllOriginalRowsAudited=True,RemainingStaticIdentityRows=nf+1,Blocks=checks)
 (root/f'terminal-lift-{part}-audit.json').write_text(json.dumps(proof,indent=2));print('TERMINAL_LIFT',part,n,counter,proof['MaximumOriginalMapResidual'],flush=True)
