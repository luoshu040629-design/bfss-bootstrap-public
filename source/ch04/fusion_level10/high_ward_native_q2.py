"""Use FLINT rationals in the unchanged exact quadratic-field operations."""
from fractions import Fraction
import random

def activate(module):
 from flint import fmpq
 rng=random.Random(25701312)
 cases=[]
 for _ in range(64):
  a=tuple(Fraction(rng.randrange(-17,18),rng.randrange(1,20)) for k in range(2))
  b=tuple(Fraction(rng.randrange(-17,18),rng.randrange(1,20)) for k in range(2))
  cases.append((a,b,module.add(a,b),module.mul(a,b),module.inv(a) if a!=(0,0) else None))
 module.F=fmpq;module.ZERO=(fmpq(0),fmpq(0));module.ONE=(fmpq(1),fmpq(0))
 checks=0
 for a,b,expected_add,expected_mul,expected_inv in cases:
  aa=module.parse([str(x) for x in a]);bb=module.parse([str(x) for x in b])
  def equal(actual,expected):return tuple(Fraction(str(x)) for x in actual)==expected
  assert equal(module.add(aa,bb),expected_add)
  assert equal(module.mul(aa,bb),expected_mul)
  checks+=2
  if expected_inv is not None:
   assert equal(module.inv(aa),expected_inv)
   assert module.mul(aa,module.inv(aa))==module.ONE
   checks+=2
  row={0:aa};module.axpy(row,{0:bb},module.ONE)
  assert equal(row.get(0,module.ZERO),expected_add);checks+=1
 return dict(Passed=True,Backend='python-flint fmpq; Q(sqrt(2)) operations unchanged',
             FractionReferenceComparisons=checks,NoFloatingPointArithmetic=True)
