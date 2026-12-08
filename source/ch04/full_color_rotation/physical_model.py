"""Exact SU(3) BFSS tensors in the full component weight basis, at g=hbar=1.

This module is independent of the SU(2) structure constants in the frozen utilities.
All polynomials are Weyl symbols with coefficients in Q(i,sqrt(2)).
"""
from collections import defaultdict
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product
import json
import sympy as sp

from . import basis as B
from . import representations as R
from .vendor.bfss.kinematics import qmul,qrot

ZERO=(Fr(0),)*4
ONE=(Fr(1),Fr(0),Fr(0),Fr(0))


def clean(poly):return {m:q for m,q in poly.items() if any(q)}
def addto(poly,monomial,q):
    old=poly.get(monomial,ZERO)
    poly[monomial]=tuple(x+y for x,y in zip(old,q))
def scaled(poly,number):return {m:tuple(number*x for x in q) for m,q in poly.items()}
def linear(terms):
    out={}
    for c,p in terms:
        for m,q in p.items():addto(out,m,tuple(c*x for x in q))
    return clean(out)
def real(q):return (Fr(q),Fr(0),Fr(0),Fr(0))
def imag(q):return (Fr(0),Fr(0),Fr(q),Fr(0))
def isqrt(q):return (Fr(0),Fr(0),Fr(0),Fr(q))


def term(poly,xs=(),ps=(),fs=(),coefficient=ONE):
    if len(set(fs))!=len(fs):return
    sign=B.perm_sign(fs)
    addto(poly,(tuple(sorted(xs)),tuple(sorted(ps)),tuple(sorted(fs))),tuple(sign*q for q in coefficient))


def parts(poly):
    return tuple({m:(q[r],q[r+2]) for m,q in poly.items() if q[r] or q[r+2]} for r in (0,1))


def join_parts(polys):
    out={}
    for r,p in enumerate(polys):
        for m,q in p.items():
            c=list(ZERO);c[r]=q[0];c[r+2]=q[1];addto(out,m,tuple(c))
    return clean(out)


def derive(poly,generator):return join_parts(tuple(B.derive(p,generator) for p in parts(poly)))


@lru_cache(None)
def tensors():
    c,v,s=R.color(),R.vector(),R.spinor()
    creators=[]
    for i in range(4):
        a=sp.zeros(16)
        for b in range(16):
            if not b>>i&1:a[b|(1<<i),b]=(-1)**((b&((1<<i)-1)).bit_count())
        creators.append(a)
    parity=sp.diag(*[(-1)**b.bit_count() for b in range(16)])
    # gamma(v)=i sqrt(2) n(v). All n(v) have rational entries.
    n=[a*parity for a in creators]+[a.T*parity for a in creators]+[parity]
    for i,j in product(range(9),repeat=2):
        assert -2*(n[i]*n[j]+n[j]*n[i])==2*v['C'][i,j]*sp.eye(16)
    for ev,es in zip(v['E']+v['F'],s['E']+s['F']):
        for j in range(9):
            assert es*n[j]-n[j]*es==sum((ev[k,j]*n[k] for k in range(9)),sp.zeros(16))
    assert all((s['C']*g)==(s['C']*g).T for g in n)
    cm=[sp.Matrix(m) for m in c['basis']]
    dual=[sum((c['C'].inv()[a,b]*cm[b] for b in range(8)),sp.zeros(3)) for a in range(8)]
    fup={(a,b,d):Fr((dual[a]*(dual[b]*dual[d]-dual[d]*dual[b])).trace())
         for a,b,d in product(range(8),repeat=3)}
    fup={k:q for k,q in fup.items() if q}
    flow={(a,b,d):Fr((cm[a]*(dual[b]*dual[d]-dual[d]*dual[b])).trace())
          for a,b,d in product(range(8),repeat=3)}
    flow={k:q for k,q in flow.items() if q}
    return c,v,s,n,dual,fup,flow


@lru_cache(None)
def build():
    c,v,s,n,dual,fup,flow=tensors()
    ci,vi,si=c['C'].inv(),v['C'].inv(),s['C'].inv()
    cpairs=[(a,b,Fr(ci[a,b])) for a,b in product(range(8),repeat=2) if ci[a,b]]
    vpairs=[(i,j,Fr(vi[i,j])) for i,j in product(range(9),repeat=2) if vi[i,j]]
    spairs=[(i,j,Fr(si[i,j])) for i,j in product(range(16),repeat=2) if si[i,j]]
    r2={};kinetic={};dilation={}
    for a,b,cc in cpairs:
        for i,j,vv in vpairs:
            term(r2,(9*a+i,9*b+j),coefficient=real(cc*vv))
            term(kinetic,ps=(9*a+i,9*b+j),coefficient=real(cc*vv/2))
            term(dilation,(9*a+i,),(9*b+j,),coefficient=real(cc*vv))
    gauge=[{} for _ in range(8)]
    for (a,b,d),ff in flow.items():
        for i,j,vv in vpairs:
            term(gauge[a],(9*b+i,),(9*d+j,),coefficient=imag(-ff*vv))
        for i,j,ss in spairs:
            term(gauge[a],fs=(16*b+i,16*d+j),coefficient=real(-ff*ss/2))
    qcp=[{} for _ in range(16)];qv=[{} for _ in range(16)];yukawa={}
    for i,j,vv in vpairs:
        mat=s['C']*n[i]*si
        for al,t in product(range(16),repeat=2):
            if not mat[al,t]:continue
            for a,b,cc in cpairs:
                term(qcp[al],ps=(9*a+j,),fs=(16*b+t,),coefficient=isqrt(cc*vv*Fr(mat[al,t])))
        mat=n[i]*si
        for al,t in product(range(16),repeat=2):
            if not mat[al,t]:continue
            for (a,b,d),ff in fup.items():
                term(yukawa,(9*a+j,),fs=(16*b+al,16*d+t),coefficient=isqrt(ff*vv*Fr(mat[al,t])/2))
    for i,ii,aa in vpairs:
        for j,jj,bb in vpairs:
            if i==j:continue
            mat=s['C']*((n[i]*n[j]-n[j]*n[i])/2)*si
            for al,t in product(range(16),repeat=2):
                if not mat[al,t]:continue
                for (a,b,d),ff in fup.items():
                    # (-i/2) F times gamma_ij = i F times n_[i n_j].
                    term(qv[al],(9*b+ii,9*d+jj),fs=(16*a+t,),coefficient=imag(ff*aa*bb*Fr(mat[al,t])))
    comms={(a,b):dual[a]*dual[b]-dual[b]*dual[a] for a,b in product(range(8),repeat=2)}
    potential={}
    for a,b,d,e in product(range(8),repeat=4):
        ff=Fr((comms[a,b]*comms[d,e]).trace())
        if not ff:continue
        for i,ii,aa in vpairs:
            for j,jj,bb in vpairs:
                term(potential,(9*a+i,9*b+j,9*d+ii,9*e+jj),coefficient=real(-ff*aa*bb/4))
    q=[linear([(1,pp),(1,vv)]) for pp,vv in zip(qcp,qv)]
    return dict(R2=clean(r2),T=clean(kinetic),D=clean(dilation),u=clean(potential),Y=clean(yukawa),
                H=linear([(1,kinetic),(1,potential),(1,yukawa)]),gauss=list(map(clean,gauge)),Q=q,
                CP=list(map(clean,qcp)),V=list(map(clean,qv)))


def super_anticommutator(left,right):
    """Exact anticommutator for f(x,p)*theta with f linear in p or quadratic in x.

    Only the fermion contraction and the first bosonic Poisson channel survive.
    The formula is also checked against the generic Weyl-Clifford product.
    """
    out={};act=B.action();barf=act['f']['bar'];barx=act['x']['bar']
    byferm=defaultdict(list);byx=defaultdict(list);byp=defaultdict(list)
    for (x,p,f),q in right.items():
        assert len(f)==1 and ((len(p)==1 and not x) or (len(x)==2 and not p))
        byferm[f[0]].append((x,p,q))
        for k,a in enumerate(x):byx[a].append((x[:k]+x[k+1:],f,q))
        for a in p:byp[a].append((x,f,q))
    for (x,p,f),q in left.items():
        assert len(f)==1 and ((len(p)==1 and not x) or (len(x)==2 and not p))
        for y,r,t in byferm.get(barf[f[0]],[]):
            pair=act['f']['pair'][f[0]];assert not pair[1]
            term(out,x+y,p+r,coefficient=tuple(pair[0]*a for a in qmul(q,t)))
        if p:
            for rest,g,t in byx.get(barx[p[0]],[]):
                if f[0]==g[0]:continue
                coef=qrot(qmul(q,t),1);pair=act['p']['pair'][p[0]][0]
                term(out,rest,fs=f+g,coefficient=tuple(-pair*a for a in coef))
        for k,a in enumerate(x):
            for rest,g,t in byp.get(barx[a],[]):
                if f[0]==g[0]:continue
                coef=qrot(qmul(q,t),1);pair=act['x']['pair'][a][0]
                term(out,x[:k]+x[k+1:]+rest,fs=f+g,coefficient=tuple(pair*a for a in coef))
    return clean(out)


@lru_cache(None)
def x_gauss():
    c,_,_,_,_,_,_=tensors();ci=c['C'].inv();source=build()
    out=[{} for _ in range(9)]
    for a,b in product(range(8),repeat=2):
        if not ci[a,b]:continue
        for i in range(9):
            for (xs,ps,fs),q in source['gauss'][b].items():
                term(out[i],(9*a+i,)+xs,ps,fs,tuple(Fr(ci[a,b])*z for z in q))
    return list(map(clean,out))


def verify_super_pair(al,be):
    source=build();_,v,s,n,_,_,_=tensors();vi=v['C'].inv()
    actual=super_anticommutator(source['Q'][al],source['Q'][be])
    expected=scaled(source['H'],2*Fr(s['C'][al,be]))
    for i,j in product(range(9),repeat=2):
        if not vi[i,j]:continue
        coeff=isqrt(2*Fr(vi[i,j])*Fr((s['C']*n[i])[al,be]))
        if not any(coeff):continue
        for m,q in x_gauss()[j].items():addto(expected,m,qmul(q,coeff))
    residual=linear([(1,actual),(-1,expected)])
    return dict(alpha=al,beta=be,coefficient_residual_terms=len(residual),passed=not residual,
                identity='anticommutator Q_s Q_t = 2 C_st H + 2 (C gamma^i)_st Tr(X_i G)')


@lru_cache(None)
def rotation_highest():
    c,v,s,_,_,_,_=tensors()
    simple=tuple(w[2:] for w in B.SIMPLE[2:])
    positive={tuple(2*int(k==i) for k in range(4)) for i in range(4)}
    positive|={tuple(2*(int(k==i)+sign*int(k==j)) for k in range(4))
               for i in range(4) for j in range(i+1,4) for sign in (-1,1)}
    generators={a:(ev,es) for a,ev,es in zip(simple,v['E'],s['E'])}
    while len(generators)<len(positive):
        old=len(generators)
        for a,(av,ass) in list(generators.items()):
            for b,(bv,bss) in list(generators.items()):
                w=tuple(x+y for x,y in zip(a,b))
                if w in positive and w not in generators:
                    ev=R.comm(av,bv);es=R.comm(ass,bss)
                    if any(ev):generators[w]=(ev,es)
        assert len(generators)>old
    ev,es=generators[(2,2,0,0)]
    ex=sp.kronecker_product(sp.eye(8),ev);ef=sp.kronecker_product(sp.eye(8),es)
    cx=sp.kronecker_product(c['C'],v['C']);cf=sp.kronecker_product(c['C'],s['C'])
    ax=ex*cx.inv();af=ef*cf.inv();out={}
    for i,j in product(range(72),repeat=2):
        if ax[i,j]:term(out,(i,),(j,),coefficient=imag(ax[i,j]))
    for i,j in product(range(128),repeat=2):
        if af[i,j]:term(out,fs=(i,j),coefficient=real(af[i,j]/2))
    return clean(out)


def verify(report=lambda **k:None):
    from . import pairing as Pa
    source=build();report(phase='built-exact-physical-polynomials',terms={k:len(source[k]) for k in ('R2','T','u','Y','H')})
    for name in ('R2','T','u','Y','H','D'):
        assert not any(derive(source[name],E) for E in B.action()['raise']),name
        assert join_parts(tuple(Pa.dagger(p) for p in parts(source[name])))==source[name],name
    hwq=source['Q'][15]
    assert all(not derive(hwq,E) for E in B.action()['raise'])
    assert all(not derive(source['gauss'][2],E) for E in B.action()['raise'])
    assert all(not derive(rotation_highest(),E) for E in B.action()['raise'])
    for al,q in enumerate(source['Q']):
        expected=scaled(source['Q'][15-al],B.action()['f']['conj'][al][0])
        assert join_parts(tuple(Pa.dagger(p) for p in parts(q)))==expected,('Q dagger',al)
    # Generic star-product check of every elementary channel type.
    tiny=[{next(iter(source['CP'][15])):next(iter(source['CP'][15].values()))},
          {next(iter(source['V'][15])):next(iter(source['V'][15].values()))}]
    for p in tiny:
        for q in tiny:
            result={}
            for i,a in enumerate(parts(p)):
                for j,b in enumerate(parts(q)):
                    z=Pa._lin([(B.Z1,Pa.star(a,b)),(B.Z1,Pa.star(b,a))])
                    for m,c in z.items():
                        coeff=list(ZERO);coeff[(i+j)%2]=c[0]*(2 if i+j==2 else 1);coeff[(i+j)%2+2]=c[1]*(2 if i+j==2 else 1);addto(result,m,tuple(coeff))
            assert clean(result)==super_anticommutator(p,q)
    return dict(PhysicalModelBuilt=True,CliffordAndSpinIntertwinerExact=True,
                ScalarInvarianceAndDaggerExact=True,SuperchargeHighestWeightAndDaggerExact=True,
                FastSuperAlgebraElementaryChannelsVerified=True,
                Full136SuperAlgebraRelationsVerified=False,
                SourceNormalization='g=hbar=1, Tr(T_a T_b)=recorded metric',
                ConversionToExistingPlotPending=True,FiniteNormDomainCheckPending=True,
                TermCounts={k:len(source[k]) for k in ('R2','T','u','Y','H')})


if __name__=='__main__':print(json.dumps(verify(lambda **k:print(json.dumps(k),flush=True)),indent=2))
