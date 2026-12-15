"""Experimental exact Q4 arithmetic with deferred numerator cancellation.

Each value is four integers over one positive denominator. Denominator
LCMs are cached; the inner loop never reduces numerator/denominator pairs.
This does not assume a theoretical global denominator or a height bound.
"""
import math
from fractions import Fraction
from functools import lru_cache

class IntegerQ4Value:
 __slots__=('parts','denominator')
 __hash__=None
 def __init__(self,parts,denominator):
  assert len(parts)==4 and denominator>0
  self.parts=tuple(parts);self.denominator=denominator
 def __len__(self):return 4
 def __iter__(self):return iter(self.parts)
 def __getitem__(self,key):return self.parts[key]
 def __eq__(self,other):
  if not isinstance(other,IntegerQ4Value):return NotImplemented
  return all(a*other.denominator==b*self.denominator for a,b in zip(self.parts,other.parts))

class IntegerQ4:
 def __init__(self):
  self.ZERO=IntegerQ4Value((0,0,0,0),1);self.ONE=IntegerQ4Value((1,0,0,0),1)
 @staticmethod
 @lru_cache(maxsize=200000)
 def _ratio(text):
  q=Fraction(text);return q.numerator,q.denominator
 @staticmethod
 @lru_cache(maxsize=200000)
 def _denominators(a,b):
  common=a//math.gcd(a,b)*b;return common,common//a,common//b
 def make(self,parts,denominator):return IntegerQ4Value(parts,denominator) if any(parts) else self.ZERO
 @lru_cache(maxsize=200000)
 def _tuple(self,values):
  rationals=[self._ratio(str(a)) for a in values];denominator=1
  for _,d in rationals:denominator=self._denominators(denominator,d)[0]
  return self.make(tuple(n*(denominator//d) for n,d in rationals),denominator)
 def parse(self,value):
  if isinstance(value,IntegerQ4Value):return value
  if isinstance(value,(tuple,list)):
   assert len(value)==4
   if any(isinstance(v,float) for v in value):raise TypeError('An exact coefficient is required')
   return self._tuple(tuple(value))
  if isinstance(value,float):raise TypeError('An exact coefficient is required')
  n,d=self._ratio(str(value));return self.make((n,0,0,0),d)
 def rational(self,value):
  if isinstance(value,float):raise TypeError('An exact scalar is required')
  n,d=self._ratio(str(value));return Fraction(n,d)
 def serial(self,value):
  value=self.parse(value);return [str(Fraction(n,value.denominator)) for n in value]
 def add(self,a,b):
  a,b=self.parse(a),self.parse(b)
  if a is self.ZERO:return b
  if b is self.ZERO:return a
  denominator,first,second=self._denominators(a.denominator,b.denominator)
  return self.make(tuple(x*first+y*second for x,y in zip(a,b)),denominator)
 def neg(self,a):
  a=self.parse(a);return self.make(tuple(-n for n in a),a.denominator)
 def conj(self,a):
  a=self.parse(a);return self.make((a[0],a[1],-a[2],-a[3]),a.denominator)
 def scale(self,a,s):
  a=self.parse(a)
  if isinstance(s,float):raise TypeError('An exact scalar is required')
  n,d=self._ratio(str(s));return self.make(tuple(n*x for x in a),a.denominator*d)
 def mul(self,a,b):
  a,b=self.parse(a),self.parse(b)
  if a is self.ZERO or b is self.ZERO:return self.ZERO
  if a is self.ONE:return b
  if b is self.ONE:return a
  parts=(a[0]*b[0]+2*a[1]*b[1]-a[2]*b[2]-2*a[3]*b[3],
   a[0]*b[1]+a[1]*b[0]-a[2]*b[3]-a[3]*b[2],
   a[0]*b[2]+2*a[1]*b[3]+a[2]*b[0]+2*a[3]*b[1],
   a[0]*b[3]+a[1]*b[2]+a[2]*b[1]+a[3]*b[0])
  return self.make(parts,a.denominator*b.denominator)
 def clear(self):self._ratio.cache_clear();self._tuple.cache_clear();self._denominators.cache_clear()

try:from .high_ward_native_q4 import NativeQ4
except ImportError:from high_ward_native_q4 import NativeQ4
class NativeQ4FastParse(NativeQ4):
 """Avoid hashing already native dynamic coefficient tuples."""
 def rational(self,value):
  if isinstance(value,self.F):return value
  return super().rational(value)
 def parse(self,value):
  if isinstance(value,tuple) and len(value)==4 and all(isinstance(a,self.F) for a in value):return value
  return super().parse(value)
 def clear(self):NativeQ4.rational.cache_clear();self._tuple.cache_clear()
