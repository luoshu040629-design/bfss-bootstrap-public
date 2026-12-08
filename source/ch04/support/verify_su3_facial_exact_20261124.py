"""Exact proof of a proposed public-code common-kernel reduction.

The modular routine chooses a square minor only. Its inverse, all column
relations and the nonzero determinant are then checked over Q(sqrt(2), i).
No small numerical eigenvalue can justify a dropped direction here.
"""
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

FIELD=QQ.algebraic_field(sp.sqrt(2),sp.I)
ZERO=(F(0),F(0))

@lru_cache(None)
def rational(q):
 q=F(q);return FIELD.from_sympy(sp.Rational(q.numerator,q.denominator))

@lru_cache(None)
def scalar(re,im):
 return rational(re[0])+rational(re[1])*FIELD.from_sympy(sp.sqrt(2))+FIELD.from_sympy(sp.I)*(rational(im[0])+rational(im[1])*FIELD.from_sympy(sp.sqrt(2)))

def qmod(q,p,s):
 a,b=q
 return (a.numerator*pow(a.denominator,-1,p)+s*b.numerator*pow(b.denominator,-1,p))%p

def verify_drop(block,drop,prime,public_pivots):
 """Return an exact common-kernel and congruence proof, or raise on mismatch."""
 n=len(block.rows);drop=sorted(set(drop));assert all(0<=d<n for d in drop)
 keep=[j for j in range(n) if j not in drop];p,ip,s=prime
 if not drop:return dict(Passed=True,Keep=keep,Drop=[],ReductionApplied=False)
 mats={};mods={}
 for i,j,re,im in block.entries:
  re_by={'constant':re[0],**{k:q for k,q in re[1]}}
  im_by={'constant':im[0],**{k:q for k,q in im[1]}}
  for key in set(re_by)|set(im_by):
   a=tuple(map(F,re_by.get(key,ZERO)));b=tuple(map(F,im_by.get(key,ZERO)))
   if i==j:assert b==ZERO,'non-Hermitian diagonal coefficient'
   if a==ZERO and b==ZERO:continue
   matrix=mats.setdefault(key,{});mod=mods.setdefault(key,np.zeros((n,n),dtype=np.int64))
   value=scalar(a,b);matrix[i,j]=matrix.get((i,j),FIELD.zero)+value
   mod[i,j]=(mod[i,j]+qmod(a,p,s)+ip*qmod(b,p,s))%p
   if i!=j:
    nb=tuple(-x for x in b);matrix[j,i]=matrix.get((j,i),FIELD.zero)+scalar(a,nb)
    mod[j,i]=(mod[j,i]+qmod(a,p,s)-ip*qmod(b,p,s))%p
 keys=sorted(mats,key=str)
 if not keep:
  assert all(not x for matrix in mats.values() for x in matrix.values()),'nonzero block cannot be entirely dropped'
  return dict(Passed=True,Keep=[],Drop=drop,RankExact=0,KernelDimensionExact=n,
              Kernel=[['1' if i==j else '0' for j in range(n)] for i in range(n)],ReductionApplied=True)
 stack=np.vstack([mods[k] for k in keys]);selected,_=public_pivots(stack[:,keep],p)
 assert len(selected)==len(keep),'retained columns are not an independent basis modulo the chosen prime'
 refs=[(keys[t//n],t%n) for t in selected]
 def value(ref,col):return mats[ref[0]].get((ref[1],col),FIELD.zero)
 def dm(columns):
  return DomainMatrix({i:{j:value(ref,col) for j,col in enumerate(columns) if value(ref,col)} for i,ref in enumerate(refs)},(len(refs),len(columns)),FIELD)
 A=dm(keep);det=A.det();assert det,'selected modular minor was not independent exactly'
 X=A.inv().matmul(dm(drop)).to_list()
 checked=0
 for key in keys:
  matrix=mats[key]
  for i in range(n):
   for d,j in enumerate(drop):
    residual=sum((matrix.get((i,k),FIELD.zero)*X[c][d] for c,k in enumerate(keep)),FIELD.zero)-matrix.get((i,j),FIELD.zero)
    assert not residual,('not a common kernel of the full pencil',str(key),i,j,str(FIELD.to_sympy(residual)))
    checked+=1
 kernel=[[FIELD.zero for _ in drop] for _ in range(n)]
 for c,k in enumerate(keep):kernel[k]=[-x for x in X[c]]
 for d,j in enumerate(drop):kernel[j][d]=FIELD.one
 embedding=[[FIELD.zero for _ in keep] for _ in range(n)]
 for c,k in enumerate(keep):embedding[k][c]=FIELD.one
 for d,j in enumerate(drop):
  for c in range(len(keep)):embedding[j][c]=FIELD.from_sympy(sp.conjugate(FIELD.to_sympy(X[c][d])))
 encode=lambda rows:[[str(FIELD.to_sympy(x)) for x in row] for row in rows]
 return dict(Passed=True,Family=block.family,Keep=keep,Drop=drop,RankExact=len(keep),KernelDimensionExact=len(drop),
    Field='Q(sqrt(2),i)',NonzeroMinorDeterminant=str(FIELD.to_sympy(det)),SelectedStackRows=[[str(k),i] for k,i in refs],
    ExactScalarColumnRelationsChecked=checked,AllCoefficientMatricesChecked=len(keys),Kernel=encode(kernel),Embedding=encode(embedding),
    Equivalence='For every real z: M_full(z) = E M_keep(z) E^dagger, and E[keep,:] = identity',
    NumericalCandidateUsed=False,ReductionApplied=True)
