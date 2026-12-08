import sys,json
from pathlib import Path
sys.path[:0]=[r'D:\CodexRuns\bfss-level8-static\python-mosek11']
import numpy as np
from scipy import sparse
root=Path(__file__).resolve().parent
def read(name):return json.loads((root/name).read_text(encoding='utf-8-sig'))
def affine(d):
 p=np.asarray(d['positions'],int).reshape(-1,2)-1
 return sparse.csr_matrix((d['values'],(p[:,0],p[:,1])),shape=d['shape']),np.asarray(d['constant'])
data=read('static-numeric-L8.json');x=np.load(root/'static-feasibility-certificate.npz')['original_values'];diags=[]
for b in data['blocks']:
 d=b['dimension'];B,c=affine(b['affine']);i,j=np.tril_indices(d);diags.append(np.maximum(.01,(B@x+c)[i==j]))
metrics=[]
for desc in read('layout-L8.json')['DynamicBlocks']:
 index=desc['Irrep'];legacy=desc['Legacy6'];order=read('static-gram-order.json')['Level6' if legacy else 'Level8']
 slot=order.index(index)+(72 if legacy else 0);g=diags[slot];n=desc['Dimension'];assert len(g)==2*n
 metric=np.r_[g[:n],g[:n],g[n:],g[n:]]
 for _ in range(3):metrics.append(metric.tolist())
metrics.append([1.]*4);metrics.extend([d.tolist() for d in diags])
(root/'fixed-metrics.json').write_text(json.dumps(dict(Blocks=metrics,PositiveFloor=.01,ChangedPSDCones=False,OriginalAuditRequired=True),indent=2))
print('FIXED_METRICS',len(metrics),flush=True)
