"""Exact Q(i,sqrt(2)) coefficient arithmetic using native FLINT rationals."""
from functools import lru_cache
class NativeQ4:
 def __init__(self):
  from flint import fmpq
  self.F=fmpq;self.ZERO=(fmpq(0),)*4;self.ONE=(fmpq(1),fmpq(0),fmpq(0),fmpq(0))
 @lru_cache(maxsize=200000)
 def rational(self,x):
  if isinstance(x,float):raise TypeError('An exact coefficient is required')
  return x if isinstance(x,self.F) else self.F(str(x))
 @lru_cache(maxsize=200000)
 def _tuple(self,q):return tuple(self.rational(x) for x in q)
 def parse(self,q):
  if not isinstance(q,(tuple,list)):return (self.rational(q),)+self.ZERO[1:]
  assert len(q)==4
  return self._tuple(tuple(q))
 def serial(self,q):return list(map(str,q))
 def add(self,a,b):return tuple(x+y for x,y in zip(self.parse(a),self.parse(b)))
 def neg(self,a):return tuple(-x for x in self.parse(a))
 def conj(self,a):
  a=self.parse(a);return a[0],a[1],-a[2],-a[3]
 def scale(self,a,s):
  s=self.rational(s);return tuple(s*x for x in self.parse(a))
 def mul(self,a,b):
  a,b=self.parse(a),self.parse(b)
  rr=a[0]*b[0]+2*a[1]*b[1];rr2=a[0]*b[1]+a[1]*b[0]
  ii=a[2]*b[2]+2*a[3]*b[3];ii2=a[2]*b[3]+a[3]*b[2]
  ri=a[0]*b[2]+2*a[1]*b[3];ri2=a[0]*b[3]+a[1]*b[2]
  ir=a[2]*b[0]+2*a[3]*b[1];ir2=a[2]*b[1]+a[3]*b[0]
  return rr-ii,rr2-ii2,ri+ir,ri2+ir2
 def clear(self):self.rational.cache_clear();self._tuple.cache_clear()

def regression(reference):
 try:from .high_ward_integer_q4 import NativeQ4FastParse
 except ImportError:from high_ward_integer_q4 import NativeQ4FastParse
 field=NativeQ4FastParse();checks=0
 for u in range(4):
  a=reference.parse([str(int(i==u)) for i in range(4)])
  assert field.conj(a)==field.parse(reference.conj(a))
  for v in range(4):
   b=reference.parse([str(int(i==v)) for i in range(4)])
   assert field.mul(a,b)==field.parse(reference.mul(a,b));checks+=1
 return field,dict(Passed=True,NativeField='FLINT fmpq Q(i,sqrt(2))',FastNativeParsingEnabled=True,ExactMultiplicationTableChecks=checks,PhysicalConjugationChecks=4,NoFloatingPointArithmetic=True)
