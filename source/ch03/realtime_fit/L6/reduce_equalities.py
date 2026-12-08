import sys,json,time
from pathlib import Path
sys.path[:0]=[r'D:\CodexRuns\bfss-level8-static\python-deps',r'D:\CodexRuns\bfss-level8-static\numeric-audit-deps']
import numpy as np
from scipy import sparse,linalg
from scipy.sparse.csgraph import connected_components
root=Path(__file__).resolve().parent
level=int(sys.argv[1]); data=json.loads((root/f'equalities-L{level}.json').read_text(encoding='utf-8-sig'))
pos=np.array(data['positions'])-1
A=sparse.csr_matrix((data['values'],(pos[:,0],pos[:,1])),shape=data['shape']); b=np.array(data['b'])
m,n=A.shape
graph=sparse.bmat([[None,A.astype(bool)],[A.T.astype(bool),None]],format='csr')
count,labels=connected_components(graph,directed=False)
rules=[]; checks=[]
for k in range(count):
    rows=np.where(labels[:m]==k)[0]; cols=np.where(labels[m:]==k)[0]
    if not len(rows): continue
    if not len(cols):
        if np.max(np.abs(b[rows]))>1e-8: raise ValueError('inconsistent constant row')
        continue
    t=time.time(); mat=A[rows][:,cols].toarray(); rhs=b[rows]
    scale=np.maximum(1,np.maximum(np.max(np.abs(mat),axis=1),np.abs(rhs)))
    ms=mat/scale[:,None]; bs=rhs/scale
    s=linalg.svdvals(ms); rank=int(np.sum(s>s[0]*1e-11))
    _,_,order=linalg.qr(ms,mode='economic',pivoting=True)
    piv=order[:rank]; free=order[rank:]
    sol,_,_,_=linalg.lstsq(ms[:,piv],np.column_stack([bs,-ms[:,free]]),cond=1e-12,lapack_driver='gelsd')
    residual=mat[:,piv]@sol-np.column_stack([rhs,-mat[:,free]])
    absres=float(np.max(np.abs(residual))); relres=float(np.max(np.abs(residual)/scale[:,None]))
    if relres>1e-7: raise ValueError((k,rank,absres,relres))
    for i,p in enumerate(piv):
        rules.append({'index':int(cols[p]+1),'constant':float(sol[i,0]),'free':[int(cols[f]+1) for f in free],'coefficients':sol[i,1:].tolist()})
    check={'block':k,'rows':len(rows),'cols':len(cols),'rank':rank,'raw_residual':absres,'scaled_residual':relres,'seconds':time.time()-t}
    checks.append(check)
    if len(cols)>20: print(check,flush=True)
(root/f'reduction-L{level}.json').write_text(json.dumps({'rules':rules,'checks':checks,'n':n,'free_count':n-len(rules)},indent=2))
print('REDUCED',level,n-len(rules),'max raw',max(c['raw_residual'] for c in checks),flush=True)
