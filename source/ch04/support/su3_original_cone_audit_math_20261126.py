from functools import lru_cache
import mpmath as mp

@lru_cache(None)
def _scalar(a,b,digits):
    assert mp.mp.dps==digits
    return mp.mpf(a.numerator)/a.denominator+mp.mpf(b.numerator)/b.denominator*mp.sqrt(2)
def scalar(q):return _scalar(q[0],q[1],mp.mp.dps)
def evaluate(a,z):return scalar(a[0])+mp.fsum(scalar(q)*z[k] for k,q in a[1])
def minus(a):return tuple(-q for q in a[0]),[(k,tuple(-v for v in q)) for k,q in a[1]]
def realified(block):
    n=len(block['Rows']);complex_=any(im[1] or any(im[0]) for _,_,_,im in block['Entries']);entries={}
    for i,j,re,im in block['Entries']:
        entries[i,j]=re
        if complex_:
            entries[n+i,n+j]=re
            if i!=j:entries[i,n+j]=minus(im);entries[j,n+i]=im
    return n*(2 if complex_ else 1),entries,complex_
def spectral_checks(primal,dual_reduced,selected):
    n=primal.rows;k=dual_reduced.rows
    assert primal.cols==n and dual_reduced.cols==k and len(selected)==k
    assert len(set(selected))==k and all(0<=i<n for i in selected)
    ep,up=mp.eigsy(primal);ex,ux=mp.eigsy(dual_reduced)
    overlap=ux.T*mp.matrix([[up[i,j] for j in range(n)] for i in selected])
    signed=mp.fsum(ex[i]*ep[j]*overlap[i,j]**2 for i in range(k) for j in range(n))
    absolute=mp.fsum(abs(ex[i]*ep[j])*abs(overlap[i,j])**2 for i in range(k) for j in range(n))
    return dict(primal_min=min(ep),dual_min=min(min(ex),mp.mpf(0)) if k<n else min(ex),
        signed_trace=signed,spectral_absolute_trace=absolute)
