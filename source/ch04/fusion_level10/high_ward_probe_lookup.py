"""Probe lookup driven by the lighter right factor and selected source pairs.

No left row is evaluated until a nonzero right coefficient can use it.
The original partitions, physical adjoint, CG factors and metric are kept.
This changes evaluation order only; the full Ward reverse index is unchanged.
"""
from functools import lru_cache
try:from .high_ward_coefficient_oracle import partitions
except ImportError:from high_ward_coefficient_oracle import partitions
try:from .high_ward_source_oracle import SourceOracle
except ImportError:from high_ward_source_oracle import SourceOracle

class ProbeLookupSourceOracle(SourceOracle):
 def __init__(self,*args,**kwargs):
  super().__init__(*args,**kwargs)
  self.by_right={}
  for left,right in self.selected_pairs or ():
   self.by_right.setdefault(right,set()).add(left)
  self.statistics=dict(RightProbes=0,ZeroRightFactorsSkipped=0,LeftEvaluations=0,LeftRowsBeforeMask=0,LeftRowsAfterMask=0)
  self._right=lru_cache(maxsize=60000)(self._right_vector)
 @lru_cache(maxsize=20000)
 def coupling(self,left_index,alpha):
  if self.reverse_vertex is None or not hasattr(self.sym,'reverse_vertex_entries'):return super().coupling(left_index,alpha)
  from fractions import Fraction
  try:from .high_ward_dual_source_cg import spinor_bilinear
  except ImportError:from high_ward_dual_source_cg import spinor_bilinear
  beta,factor=spinor_bilinear(getattr(self.O,'exact',self.O))[alpha];Q=self.Q
  lm=self.lmeta['OutputComponentMetricFactors']['Spin'];rm=self.rmeta['OutputComponentMetricFactors']['Spin'];out=[]
  for ri,c in self.sym.reverse_vertex_entries(self.reverse_vertex,len(rm),left_index,beta):
   scale=Fraction(str(rm[ri]))/Fraction(str(lm[left_index]));value=Q.mul(Q.conj(c),Q.scale(factor,scale))
   if any(value):out.append((ri,value))
  return tuple(out)
 def _right_vector(self,ci,ri,mon):return self.vector(self.right,ci,ri,mon,rows=self.right_rows)
 @lru_cache(maxsize=150000)
 def coefficients(self,alpha,mon):
  if tuple(map(len,mon))!=self.grade:return ()
  Q=self.Q;metric=self.lmeta['OutputComponentMetricFactors'];out={}
  for lm,rm,sign in partitions(mon,self.left_grade):
   weight=tuple(-i for i in self.O.weight(lm))
   colors=self.O.weight_indices('color',tuple(self.channel['LeftColor']),weight[:2])
   spins=self.O.weight_indices('spin',tuple(self.channel['LeftSpin']),weight[2:])
   for li in spins:
    for ri,c in self.coupling(li,alpha):
     for ci in colors:
      self.statistics['RightProbes']+=1;right=self._right(ci,ri,rm)
      if not right:self.statistics['ZeroRightFactorsSkipped']+=1;continue
      wanted=None
      if self.selected_pairs is not None:
       wanted=tuple(sorted({lr for rr,b in right for lr in self.by_right.get(rr,())}))
       self.statistics['LeftRowsBeforeMask']+=len(self.left_rows);self.statistics['LeftRowsAfterMask']+=len(wanted)
       if not wanted:continue
      self.statistics['LeftEvaluations']+=1
      left=self.vector(self.left,ci,li,lm,dagger=True,relabel=bool(self.relabel),rows=wanted)
      factor=Q.scale(c,sign*metric['Color'][ci]*metric['Spin'][li])
      for lr,a in left:
       for rr,b in right:
        key=lr,rr
        if self.selected_pairs is not None and key not in self.selected_pairs:continue
        value=Q.add(out.get(key,Q.ZERO),Q.mul(factor,Q.mul(a,b)))
        if any(value):out[key]=value
        else:out.pop(key,None)
  return tuple(sorted(out.items()))
