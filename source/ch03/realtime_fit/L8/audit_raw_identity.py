"""Original 6158-coordinate certificate identity, without a reduced-row shortcut."""
import json,sys,argparse,hashlib
from pathlib import Path
sys.path[:0]=[r'D:\CodexRuns\bfss-level8-static\python-mosek11']
import numpy as np
from scipy import sparse,linalg
from scipy.sparse.csgraph import connected_components
root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--key',required=True);args=ap.parse_args()
def read(name):return json.loads((root/name).read_text(encoding='utf-8-sig'))
def affine(d):
 p=np.asarray(d['positions'],int).reshape(-1,2)-1
 return sparse.csr_matrix((d['values'],(p[:,0],p[:,1])),shape=d['shape']),np.asarray(d['constant'])
row=read(args.key+'-result.json');t=row['Time'];values=np.load(root/(args.key+'-certificate.npz'))['values'];names=read('variable-names-L8.json');vp={s:i for i,s in enumerate(names)}
certificate_hash=hashlib.sha256((root/(args.key+'-certificate.npz')).read_bytes()).hexdigest()
stat=read('static-numeric-L8.json');npv=stat['n'];q=np.zeros(npv+1)
def scalar(expr,local):
 a=np.zeros(npv+1);a[-1]+=expr['constant']
 for pos,v in zip(expr['linear_positions'],expr['linear_values']):
  j=pos[1]-1
  if j<npv:a[j]+=v
  else:a[-1]+=v*values[vp[local[j-npv]]]
 for pos,v in zip(expr['quadratic_positions'],expr['quadratic_values']):
  i,j=pos[1]-1,pos[2]-1
  if j<npv and i>=npv:i,j=j,i
  if not i<npv<=j:raise ValueError(('non-bilinear original identity',pos))
  a[i]+=v*values[vp[local[j-npv]]]
 return a
for index in range(1,28):
 d=read(f'numeric-blocks/block-{index}.json');q+=scalar(d['boundary'],d['variables'])-t*scalar(d['integral'],d['variables'])
q[-1]-=9*0.4117468457181111*(values[vp['bfssFullEnd$1']]+values[vp['bfssFullEnd$2']])
model=read(f"numeric-L8-{row['Component']}-sign{row['Sign']}.json");q[-1]-=values[model['ell']-1]
for block,mat in zip(stat['blocks'],read('static-dual-layout-L8.json')):
 B,b=affine(block['affine']);dim=block['dimension'];i,j=np.tril_indices(dim)
 y=np.asarray([values[vp[mat[a][bb]]] for a,bb in zip(i,j)])*np.where(i==j,1.,2.)
 q[:-1]-=B.T@y;q[-1]-=b@y
eq=read('equalities-L8.json');p=np.asarray(eq['positions'])-1;A=sparse.csr_matrix((eq['values'],(p[:,0],p[:,1])),shape=eq['shape']);b=np.asarray(eq['b']);m,n=A.shape
_,labels=connected_components(sparse.bmat([[None,A.astype(bool)],[A.T.astype(bool),None]],format='csr'),directed=False)
lam=np.zeros(m);ranks=[]
for k in np.unique(labels[m:]):
 rows=np.flatnonzero(labels[:m]==k);cols=np.flatnonzero(labels[m:]==k)
 if not len(rows):continue
 path=root/f'identity-svd-component-{int(k)}.npz'
 if path.exists():
  z=np.load(path);u=z['u'];s=z['s'];vh=z['vh'];scale=z['scale']
 else:
  a=A[rows][:,cols].toarray();scale=np.maximum(1.,np.maximum(abs(a).max(axis=1),abs(b[rows])))
  u,s,vh=linalg.svd(a/scale[:,None],full_matrices=False);rank=int(np.sum(s>max(1.,s[0])*1e-11));u=u[:,:rank];s=s[:rank];vh=vh[:rank]
  np.savez_compressed(path,u=u,s=s,vh=vh,scale=scale)
 lam[rows]=(u@((vh@q[cols])/s))/scale;ranks.append(len(s))
res=float(max(np.max(abs(q[:-1]-A.T@lam)),abs(q[-1]+b@lam)));passed=res<=1e-8
row.update(OriginalStaticIdentityCoefficientResidual=res,OriginalStaticIdentityPassed=passed,
 OriginalStaticPrimalCoordinates=npv,OriginalStaticEqualityRows=m,OriginalStaticEqualityMultipliersRank=sum(ranks),CertificateSHA256=certificate_hash)
row['Passed']=bool(row['Passed'] and passed)
(root/(args.key+'-result.json')).write_text(json.dumps(row,indent=2))
np.savez_compressed(root/(args.key+'-original-identity.npz'),multipliers=lam,raw_identity=q)
replay=dict(part=row['Component'],sign=row['Sign'],time=t,values=values.tolist(),original_static_multipliers=lam.tolist(),certificate_sha256=certificate_hash)
(root/('replay-rt-'+args.key+'.json')).write_text(json.dumps(replay))
print('ORIGINAL_IDENTITY',json.dumps(dict(Key=args.key,Residual=res,Passed=passed)),flush=True)
if not passed:raise SystemExit(2)
