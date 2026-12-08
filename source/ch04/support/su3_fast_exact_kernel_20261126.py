"""Modular kernel candidates, proved by exact arithmetic in Q(sqrt(2),i).

The candidate generation uses no tensor projection. A nonzero modular minor
proves characteristic-zero independence; all column relations are checked
against every exact coefficient matrix before a direction can be removed.
"""
import math
from fractions import Fraction as F
import numpy as np
Z=(F(0),)*4;ONE=(F(1),F(0),F(0),F(0))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def conjugate(a):return a[0],a[1],-a[2],-a[3]
def mul(a,b):
    def pair(u,v):return u[0]*v[0]+2*u[1]*v[1],u[0]*v[1]+u[1]*v[0]
    r,s,t,u=pair(a[:2],b[:2]),pair(a[2:],b[2:]),pair(a[:2],b[2:]),pair(a[2:],b[:2])
    return r[0]-s[0],r[1]-s[1],t[0]+u[0],t[1]+u[1]
def value(a,p,ip,s):
    v=[q.numerator*pow(q.denominator,-1,p)%p for q in a]
    return (v[0]+s*v[1]+ip*(v[2]+s*v[3]))%p
def solve_mod(a,b,p):
    n=len(a);k=b.shape[1];m=np.concatenate((a,b),axis=1).astype(np.int64,copy=True)%p;det=1
    for c in range(n):
        pivot=next((i for i in range(c,n) if m[i,c]),None)
        if pivot is None:return None,0
        if pivot!=c:m[[c,pivot]]=m[[pivot,c]];det=-det
        v=int(m[c,c]);det=det*v%p;m[c]=m[c]*pow(v,-1,p)%p
        for i in range(n):
            if i!=c and m[i,c]:m[i]=(m[i]-int(m[i,c])*m[c])%p
    return m[:,n:n+k],det%p
def ratrec(x,m):
    bound=math.isqrt(m//2);a,b,u,v=m,int(x),0,1
    while b>bound:
        q=a//b;a,b=b,a-q*b;u,v=v,u-q*v
    if not v or abs(v)>bound:return None
    f=F(b,v)
    return f if math.gcd(f.denominator,m)==1 and (f.numerator-f.denominator*x)%m==0 else None
def coefficient_matrices(block):
    n=len(block.rows);mats={}
    for i,j,re,im in block.entries:
        real={'constant':re[0],**dict(re[1])};imag={'constant':im[0],**dict(im[1])}
        for key in set(real)|set(imag):
            a=tuple(map(F,real.get(key,(0,0))))+tuple(map(F,imag.get(key,(0,0))))
            assert i!=j or a[2:]==(0,0)
            if a==Z:continue
            m=mats.setdefault(key,{})
            m[i,j]=add(m.get((i,j),Z),a)
            if i!=j:m[j,i]=add(m.get((j,i),Z),conjugate(a))
    return mats
def verify_drop_fast(block,drop,primes,public_pivots,fallback=None):
    n=len(block.rows);drop=sorted(set(drop));assert all(0<=d<n for d in drop)
    keep=[i for i in range(n) if i not in drop]
    if not drop:return dict(Passed=True,Keep=keep,Drop=[],ReductionApplied=False)
    mats=coefficient_matrices(block);keys=sorted(mats,key=str)
    if not keep:
        assert all(a==Z for m in mats.values() for a in m.values())
        return dict(Passed=True,Keep=[],Drop=drop,RankExact=0,KernelDimensionExact=n,ReductionApplied=True,AllCoefficientMatricesChecked=len(keys),KernelFourComponents=[[ONE if i==j else Z for j in range(n)] for i in range(n)])
    p,ip,s=primes[0];assert ip*ip%p==p-1 and s*s%p==2
    stack=np.asarray([[value(mats[key].get((i,j),Z),p,ip,s) for j in range(n)] for key in keys for i in range(n)],dtype=np.int64)
    selected,_=public_pivots(stack[:,keep],p);assert len(selected)==len(keep)
    refs=[(keys[t//n],t%n) for t in selected]
    def matrix(cols,q,ii,ss):return np.asarray([[value(mats[key].get((i,j),Z),q,ii,ss) for j in cols] for key,i in refs],dtype=np.int64)
    _,det=solve_mod(matrix(keep,p,ip,s),matrix(drop,p,ip,s),p);assert det
    modulus=1;residues=[[[0]*4 for _ in drop] for _ in keep];candidate=None;used=[];checked=0
    for q,ii,ss in primes:
        assert ii*ii%q==q-1 and ss*ss%q==2
        values=[]
        try:
            for root,imaginary in ((ss,ii),(ss,-ii),(-ss,ii),(-ss,-ii)):
                x,d=solve_mod(matrix(keep,q,imaginary,root),matrix(drop,q,imaginary,root),q)
                if not d:break
                values.append(x)
        except ValueError:continue # A denominator may make this prime unsuitable.
        if len(values)!=4:continue
        v0,v1,v2,v3=values
        parts=((v0+v1+v2+v3)*pow(4,-1,q)%q,
               (v0+v1-v2-v3)*pow(4*ss,-1,q)%q,
               (v0-v1+v2-v3)*pow(4*ii,-1,q)%q,
               (v0-v1-v2+v3)*pow(4*ss*ii,-1,q)%q)
        inverse=pow(modulus,-1,q);newmod=modulus*q;possible=True;x=[]
        for a in range(len(keep)):
            row=[]
            for b in range(len(drop)):
                fields=[]
                for part in range(4):
                    old=residues[a][b][part];v=(old+modulus*((int(parts[part][a,b])-old)*inverse%q))%newmod
                    residues[a][b][part]=v;f=ratrec(v,newmod);possible&=f is not None;fields.append(f)
                row.append(tuple(fields))
            x.append(row)
        modulus=newmod;used.append(q)
        if not possible:continue
        valid=True;checked=0
        for key in keys:
            m=mats[key]
            for i in range(n):
                for d,j in enumerate(drop):
                    total=Z
                    for a,k in enumerate(keep):
                        c=m.get((i,k),Z)
                        if c!=Z and x[a][d]!=Z:total=add(total,mul(c,x[a][d]))
                    checked+=1
                    if total!=m.get((i,j),Z):valid=False;break
                if not valid:break
            if not valid:break
        if valid:candidate=x;break
    if candidate is None:
        if fallback:return fallback(block,drop,primes[0],public_pivots)
        raise AssertionError('No modular candidate closed every exact column relation')
    kernel=[[Z for _ in drop] for _ in range(n)];embedding=[[Z for _ in keep] for _ in range(n)]
    for a,k in enumerate(keep):
        kernel[k]=[neg(v) for v in candidate[a]];embedding[k][a]=ONE
    for d,j in enumerate(drop):
        kernel[j][d]=ONE
        for a in range(len(keep)):embedding[j][a]=conjugate(candidate[a][d])
    return dict(Passed=True,Keep=keep,Drop=drop,RankExact=len(keep),KernelDimensionExact=len(drop),
        Field='Q(sqrt(2),i)',CoefficientEncoding='four exact fractions a,b,c,d for a+b*sqrt(2)+i*(c+d*sqrt(2))',
        ExactScalarColumnRelationsChecked=checked,AllCoefficientMatricesChecked=len(keys),
        KernelFourComponents=kernel,EmbeddingFourComponents=embedding,
        NonzeroMinorProof=dict(Prime=p,SqrtMinusOne=ip,SqrtTwo=s,DeterminantModuloPrime=det,DenominatorsInvertible=True,SelectedStackRows=refs,MinorResidues=matrix(keep,p,ip,s).tolist()),
        CandidatePrimes=used,EveryCoefficientMatrixCheckedExactly=True,NumericalCandidateUsed=False,ReductionApplied=True,
        Equivalence='For every real z: M_full(z)=E M_keep(z) E^dagger; E[keep,:]=identity')
