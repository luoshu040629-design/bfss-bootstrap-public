"""PBW highest-weight sectors over all SU(3) x Spin(9) colors."""
from collections import defaultdict
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path

from .vendor.bfss.basis import (Z0,Z1,zadd,zconj,zmul,zsum,perm_sign,exact_kernel,
    primes_i,zmod,matmul_mod,_sparse_mod,_kernel_exact,vec_mod)

NX,NF=72,128
SIMPLE=((2,-1,0,0,0,0),(-1,2,0,0,0,0),(0,0,2,-2,0,0),
        (0,0,0,2,-2,0),(0,0,0,0,2,-2),(0,0,0,0,0,2))


@lru_cache(None)
def action():
    data=json.loads(Path(__file__).with_name('action.json').read_text())
    result={}
    for kind in 'xpf':
        d=data[kind]
        result[kind]=dict(wt=list(map(tuple,d['weights'])),bar=d['bar'],
                          pair=[(Fr(q),Fr(0)) for q in d['pair']],
                          norm=list(map(Fr,d['norm'])),conj=[(Fr(q),Fr(0)) for q in d['conj']])
    for name,label in [('raise','raising'),('lower','lowering')]:
        result[name]=[{kind:{int(i):[(j,(Fr(q),Fr(0))) for j,q in images]
                             for i,images in data[kind][label][r].items()} for kind in 'xpf'}
                      for r in range(6)]
    return result


def derive(poly,generator):
    result=defaultdict(lambda:Z0)
    for monomial,coefficient in poly.items():
        for group,kind in enumerate('xpf'):
            for position,source in enumerate(monomial[group]):
                for target,multiplier in generator[kind].get(source,[]):
                    seq=list(monomial[group]);seq[position]=target
                    if kind=='f' and len(set(seq))!=len(seq):
                        continue
                    sign=perm_sign(seq) if kind=='f' else 1
                    key=list(monomial);key[group]=tuple(sorted(seq));key=tuple(key)
                    value=zmul(coefficient,multiplier)
                    result[key]=zadd(result[key],(sign*value[0],sign*value[1]))
    return {m:z for m,z in result.items() if z!=Z0}


@lru_cache(None)
def parts(kind,degree):
    weights=action()[kind]['wt']
    out=defaultdict(list)
    sequence=combinations if kind=='f' else combinations_with_replacement
    for monomial in sequence(range(len(weights)),degree):
        weight=tuple(sum(weights[j][i] for j in monomial) for i in range(6))
        out[weight].append(monomial)
    return dict(out)


def monomials(grade,weight):
    a,b,c=grade
    xs=parts('x',a);ps=parts('p',b);fs=parts('f',c)
    result=[]
    for wx,xx in xs.items():
        for wp,pp in ps.items():
            needed=tuple(v-x-y for v,x,y in zip(weight,wx,wp))
            ff=fs.get(needed,[])
            if ff:
                result.extend((x,p,f) for x in xx for p in pp for f in ff)
    return result


def spin_dimension(weight):
    from math import prod
    rho=(7,5,3,1)
    numerator=tuple(x+r for x,r in zip(weight,rho))
    def factor(v):
        return prod(v)*prod(v[i]**2-v[j]**2 for i in range(4) for j in range(i+1,4))
    value,base=factor(numerator),factor(rho)
    assert value%base==0
    return value//base


def dimension(weight):
    a,b=weight[:2]
    return ((a+1)*(b+1)*(a+b+2)//2)*spin_dimension(weight[2:])


def weight_of(m):
    return tuple(sum(action()[kind]['wt'][j][i] for kind,seq in zip('xpf',m) for j in seq) for i in range(6))


def highest_weight_sector(grade,weight,expected,progress=lambda **kw:None):
    progress(phase='listing-PBW-monomials')
    mons=monomials(tuple(grade),tuple(weight))
    if not mons:
        raise ArithmeticError('A positive character multiplicity has no highest-weight monomials')
    progress(phase='building-exact-raising-matrix',columns=len(mons))
    rows=[]
    for generator in action()['raise']:
        image=defaultdict(dict)
        for i,m in enumerate(mons):
            for target,q in derive({m:Z1},generator).items():
                image[target][i]=q
        rows.extend(image.values())
    assert all(q[1]==0 for row in rows for q in row.values())
    used=[]
    def matrix(p,ip):
        used.append(p)
        progress(phase='modular-kernel',prime=p,rows=len(rows),columns=len(mons))
        return _sparse_mod(rows,len(mons),p,ip)
    vectors=exact_kernel(matrix,len(mons),True)
    assert len(vectors)==expected,(grade,weight,len(vectors),expected)
    sparse=[{j:q[0] for j,q in enumerate(v) if q!=Z0} for v in vectors]
    progress(phase='exact-unreduced-replay',vectors=len(vectors))
    for row in rows:
        for v in sparse:
            if sum((q[0]*v.get(j,0) for j,q in row.items()),Fr(0)):
                raise ArithmeticError('Highest-weight vector failed exact original raising equations')
    independent={}
    for v in sparse:
        v=v.copy()
        while v:
            p=min(v);q=v.pop(p)
            if p not in independent:
                independent[p]={j:a/q for j,a in v.items()}
                break
            for j,a in independent[p].items():
                z=v.get(j,0)-q*a
                if z:v[j]=z
                else:v.pop(j,None)
        else:raise ArithmeticError('Highest-weight vectors are dependent')
    return dict(grade=grade,highest_weight=weight,character_multiplicity=expected,dimension=dimension(weight),
                monomials=mons,vectors=[{str(k):[str(q),'0'] for k,q in v.items()} for v in sparse],
                raising_matrix_rows=len(rows),raising_matrix_columns=len(mons),kernel_rank=len(mons)-len(vectors),
                modular_primes=sorted(set(used)),exact_all_raising_rows_annihilated=True,
                vectors_independent_exactly=True,complete_by_independent_Weyl_character=True,
                finite_norm_screen='not yet applied; formal representation basis',
                coefficient_field='rational coefficients in the recorded complex weight basis')
