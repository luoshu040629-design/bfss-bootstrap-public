"""Lift each static certificate identity to all 396 original primal coordinates."""
import json
import sys
from pathlib import Path
sys.path[:0]=[r'D:\CodexRuns\bfss-level8-static\python-mosek11']
import numpy as np
from scipy import sparse,linalg
ROOT=Path('D:/CodexRuns/bfss-realtime-ungauged-radius-20261204/L6')
def read(name):return json.loads((ROOT/name).read_text(encoding='utf-8-sig'))
def affine(d):
    p=np.array(d['positions'],int).reshape(-1,2)-1
    return sparse.csr_matrix((d['values'],(p[:,0],p[:,1])),shape=d['shape']),np.array(d['constant'])
eq=read('equalities-L6.json');p=np.array(eq['positions'])-1
A=sparse.csr_matrix((eq['values'],(p[:,0],p[:,1])),shape=eq['shape'])
E=np.column_stack([A.toarray(),-np.array(eq['b'])])
scale=np.maximum(1.,np.max(abs(E),axis=1));Es=E/scale[:,None]
u,s,vh=linalg.svd(Es,full_matrices=False);rank=int(np.sum(s>max(1.,s[0])*1e-12))
assert rank==287
records=[];multipliers=[];cache={}
for row in read('realtime-results.json'):
    part,sign,t=row['Component'],row['Sign'],row['Time'];key=(part,sign)
    if key not in cache:
        data=read(f'raw-identity-{part}-sign{sign}.json')
        cache[key]=[affine(data[k]) for k in ['base','time']]
    (B,b),(T,c)=cache[key]
    x=np.load(ROOT/(row['Key']+'-certificate.npz'))['values']
    q=(B+t*T)@x+b+t*c
    lam=((vh[:rank]@q)/s[:rank])@u[:,:rank].T/scale
    residual=float(np.max(abs(q-lam@E)))
    replay_path=ROOT/('replay-rt-'+row['Key']+'.json')
    replay=json.loads(replay_path.read_text())
    replay['original_static_multipliers']=lam.tolist()
    replay_path.write_text(json.dumps(replay,indent=2))
    record=dict(Time=t,Component=part,Sign=sign,OriginalStaticCoordinates=396,
                OriginalStaticEqualityRows=552,OriginalIdentityCoefficientResidual=residual,
                Passed=residual<=1e-8)
    records.append(record);multipliers.append(lam)
result=dict(OriginalStaticEqualityRank=rank,AuditedDirections=len(records),
            MaximumOriginalIdentityCoefficientResidual=max(r['OriginalIdentityCoefficientResidual'] for r in records),
            Passed=all(r['Passed'] for r in records),Directions=records)
(ROOT/'original-static-identity-audit.json').write_text(json.dumps(result,indent=2))
np.savez_compressed(ROOT/'original-static-equality-multipliers.npz',multipliers=np.array(multipliers),
                    times=np.array([r['Time'] for r in records]),signs=np.array([r['Sign'] for r in records]),
                    parts=np.array([r['Component'] for r in records]))
print(json.dumps({k:v for k,v in result.items() if k!='Directions'},indent=2))
if not result['Passed']:raise SystemExit(2)
