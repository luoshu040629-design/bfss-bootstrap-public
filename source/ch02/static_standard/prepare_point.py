from pathlib import Path
import os,sys,json,time
os.environ['OPENBLAS_NUM_THREADS']='2'
os.environ['OMP_NUM_THREADS']='2'
import numpy as np
from scipy import sparse,linalg,io
from scipy.sparse.csgraph import connected_components
P=Path(sys.argv[1]);meta=json.loads((P/'source.json').read_text())
def vec(n):return np.loadtxt(P/n).reshape(-1)
A=io.mmread(P/'equality.mtx').tocsr();c=vec('constant.csv')
G=io.mmread(P/'psd-gradient.mtx').tocsr();f=vec('psd-center.csv');obj=vec('objective.csv')
pattern=A.copy();pattern.data=np.ones(pattern.nnz)
nc,labels=connected_components(pattern.T@pattern,directed=False)
transfer=[];offset=np.zeros(A.shape[1]);reports=[]
for label in range(nc):
 cols=np.flatnonzero(labels==label);rows=np.flatnonzero(np.asarray(A[:,cols].getnnz(axis=1)).ravel())
 if not len(rows):
  T=np.zeros((A.shape[1],len(cols)));T[cols]=np.eye(len(cols));transfer.append(T);continue
 B=A[rows][:,cols].toarray();scale=np.maximum(np.max(abs(B),axis=1),1.)
 U,s,Vh=linalg.svd(B/scale[:,None],full_matrices=False,lapack_driver='gesdd')
 rank=int(np.sum(s>s[0]*1e-10));z=Vh[:rank].T@((U[:,:rank].T@(-c[rows]/scale))/s[:rank])
 offset[cols]=z
 T=np.zeros((A.shape[1],len(cols)-rank));T[cols]=Vh[rank:].T;transfer.append(T)
 reports.append(dict(columns=len(cols),rows=len(rows),rank=rank,free=len(cols)-rank,cutoff=float(s[0]*1e-10)))
 print('SVD',meta['Level'],meta['X2'],reports[-1],flush=True)
 del B,U,s,Vh
T=np.concatenate(transfer,axis=1);del transfer
eq_offset=float(np.max(abs(A@offset+c)));eq_null=float(np.max(abs(A@T)))
center=f+G@offset;grad=G@T;og=obj@T;k0=float(meta['ObjectiveConstant']+obj@offset)
dims=meta['Dimensions'];blocks=[];grad_blocks=[[] for _ in range(T.shape[1])];start=0
for n in dims:
 idx=np.tril_indices(n);count=len(idx[0]);b=np.zeros((n,n));b[idx]=center[start:start+count];b=b+b.T-np.diag(np.diag(b));blocks.append(b)
 for j in range(T.shape[1]):
  b=np.zeros((n,n));b[idx]=grad[start:start+count,j];b=b+b.T-np.diag(np.diag(b));grad_blocks[j].append(b)
 start+=count
scales=1/np.maximum(np.max(abs(grad),axis=0),np.maximum(abs(og),1.))
model=dict(Level=meta['Level'],X2=meta['X2'],BlockDimensions=dims,CenterBlocks=[b.tolist() for b in blocks],OriginBlocks=[b.tolist() for b in blocks],BlockGradients=[[b.tolist() for b in arr] for arr in grad_blocks],ObjectiveGradient=og.tolist(),ConstraintScales=scales.tolist(),SeedValues=[0.]*len(og),CenterK=k0,OriginK=k0)
model['SolverConfiguration']='large-N-finite-N-standard-native-Gram'
(P/'finite-standard-input.json').write_text(json.dumps(model),encoding='utf-8')
np.savez_compressed(P/'parameterization.npz',offset=offset,transfer=T)
io.mmwrite(P/'original-equality-double.mtx',A)
(P/'reduction-audit.json').write_text(json.dumps(dict(method='row-scaled numerical SVD',relative_rank_tolerance=1e-10,original_variables=A.shape[1],free_variables=T.shape[1],equality_offset_residual=eq_offset,equality_null_residual=eq_null,components=reports),indent=2))
print('PREPARED',meta['Level'],meta['X2'],T.shape[1],eq_offset,eq_null,flush=True)
