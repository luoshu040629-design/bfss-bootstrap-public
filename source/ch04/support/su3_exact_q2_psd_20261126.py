"""Exact pivoted Schur-complement PSD proof over Q(sqrt(2)).

Zero and negative pivots are decided algebraically, without an eigenvalue
tolerance. This is for structural recession-ray certificates, not a claim
that the physical Ward domain has been proved.
"""
from fractions import Fraction as F
from su3_full_20261121.vendor.bfss import sdp
Z=sdp.ZERO

def sign(q):
    r,s=q
    if not s:return (r>0)-(r<0)
    if not r:return (s>0)-(s<0)
    if r>0 and s>0:return 1
    if r<0 and s<0:return -1
    delta=r*r-2*s*s;assert delta
    return ((delta>0)-(delta<0))*(1 if r>0 else -1)
def negate(q):return tuple(-v for v in q)
def get(matrix,i,j):return matrix.get((min(i,j),max(i,j)),Z)


def prove_psd(n,entries):
    assert all(0<=i<=j<n for i,j in entries)
    matrix={ij:q for ij,q in entries.items() if q!=Z};active=list(range(n));pivots=[];zeros=[]
    while active:
        diagonal={i:get(matrix,i,i) for i in active}
        negative=next((i for i,q in diagonal.items() if sign(q)<0),None)
        if negative is not None:return dict(Passed=False,Reason='exact negative Schur diagonal',Row=negative,Value=diagonal[negative])
        zero=[i for i,q in diagonal.items() if q==Z]
        for i in zero:
            if any(get(matrix,i,j)!=Z for j in active if j!=i):return dict(Passed=False,Reason='exact zero diagonal with nonzero row',Row=i)
        if zero:
            zeros.extend(zero);active=[i for i in active if i not in zero]
            matrix={ij:q for ij,q in matrix.items() if not(set(ij)&set(zero))}
        if not active:break
        pivot=active[0]
        for i in active[1:]:
            if sign(sdp.qadd(diagonal[i],negate(diagonal[pivot])))>0:pivot=i
        value=get(matrix,pivot,pivot);assert sign(value)>0
        column={i:get(matrix,i,pivot) for i in active if i!=pivot};inverse=sdp.qinv(value)
        rest=[i for i in active if i!=pivot]
        for a,i in enumerate(rest):
            if column[i]==Z:continue
            for j in rest[a:]:
                if column[j]==Z:continue
                correction=sdp.qmul(sdp.qmul(column[i],column[j]),inverse)
                q=sdp.qadd(get(matrix,i,j),negate(correction));key=(min(i,j),max(i,j))
                if q==Z:matrix.pop(key,None)
                else:matrix[key]=q
        pivots.append(dict(Row=pivot,Value=value,Column=column))
        matrix={ij:q for ij,q in matrix.items() if pivot not in ij};active=rest
    assert len(pivots)+len(zeros)==n
    return dict(Passed=True,RankExact=len(pivots),NullityExact=len(zeros),
                PositivePivots=pivots,ZeroSchurRows=zeros,Method='exact Q(sqrt2) pivoted Schur complements',EigenvalueTolerance=None)


def evaluate(a,point):
    value=a[0]
    for k,q in a[1].items():value=sdp.qadd(value,sdp.qmul(q,point[k]))
    return value
