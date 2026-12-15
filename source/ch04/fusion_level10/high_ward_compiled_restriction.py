"""Compile the fixed affine quotient once instead of reducing every row anew."""

class CompiledRestriction:
 def __init__(self,back,free,released,gauges,basis,A):
  self.back=back;self.free=free;self.released=released;self.gauges=gauges;self.A=A;self.rules={};self.raw_rules={}
  pivots={min(row):row for row in basis};assert len(pivots)==len(basis)
  for pivot,row in sorted(pivots.items(),reverse=True):
   assert row[pivot]==A.ONE and all(j>=pivot for j in row)
   out={}
   for j,q in row.items():
    if j==pivot:continue
    target=self.rules[j] if j in pivots else {j:A.ONE}
    A.axpy(out,target,(-q[0],-q[1]))
   self.rules[pivot]=out
 def raw_rule(self,j):
  if j in self.raw_rules:return self.raw_rules[j]
  A=self.A;assert 0<=j<6654
  if j in self.back:original=dict(self.back[j])
  else:assert j in self.free;original={j:A.ONE}
  for k,vector in enumerate(self.released):
   if j in vector:A.axpy(original,{6654+k:vector[j]},A.ONE)
  for k,vector in enumerate(self.gauges):
   q=vector.get(j,A.ZERO)
   if q!=A.ZERO:A.axpy(original,{-2+k:q},A.ONE)
  out={}
  for k,q in original.items():A.axpy(out,self.rules.get(k,{k:A.ONE}),q)
  self.raw_rules[j]=out;return out
 def apply(self,original):
  try:from .high_ward_joint_nuisance import split_raw
  except ImportError:from high_ward_joint_nuisance import split_raw
  physical,aux=split_raw(original,self.A);out={}
  for j,q in aux.items():self.A.axpy(out,self.rules.get(j,{j:self.A.ONE}),q)
  for j,q in physical.items():self.A.axpy(out,self.raw_rule(j),q)
  return out
