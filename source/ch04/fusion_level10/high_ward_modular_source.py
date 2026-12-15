"""Two split embeddings preserve physical conjugation during modular screening."""
from functools import lru_cache
class Residues(tuple):pass
class SplitField:
 def __init__(self,prime,root2,imaginary):
  assert prime%8==1 and root2*root2%prime==2 and imaginary*imaginary%prime==prime-1
  self.p=prime;self.root2=root2;self.imaginary=imaginary
  self.ZERO=Residues((0,0));self.ONE=Residues((1,1))
 @lru_cache(maxsize=100000)
 def rational(self,x):
  from fractions import Fraction
  if isinstance(x,float):raise TypeError('An exact source coefficient is required')
  q=Fraction(str(x));den=q.denominator%self.p
  if not den:raise ZeroDivisionError('Bad screening prime denominator')
  return q.numerator%self.p*pow(den,-1,self.p)%self.p
 def parse(self,q):
  if isinstance(q,Residues):return q
  if not isinstance(q,(tuple,list)):return Residues((self.rational(q),)*2)
  assert len(q)==4,'Only explicit Q(i,sqrt(2)) values or tagged residues are accepted'
  return self.embedding(tuple(q))
 @lru_cache(maxsize=200000)
 def embedding(self,q):
  a,b,c,d=map(self.rational,q);real=(a+self.root2*b)%self.p;imag=self.imaginary*(c+self.root2*d)%self.p
  return Residues(((real+imag)%self.p,(real-imag)%self.p))
 def add(self,a,b):return Residues(tuple((x+y)%self.p for x,y in zip(self.parse(a),self.parse(b))))
 def neg(self,a):return Residues(tuple(-x%self.p for x in self.parse(a)))
 def mul(self,a,b):return Residues(tuple(x*y%self.p for x,y in zip(self.parse(a),self.parse(b))))
 def scale(self,a,s):
  factor=self.rational(s);return Residues(tuple(x*factor%self.p for x in self.parse(a)))
 def conj(self,a):return Residues(tuple(reversed(self.parse(a))))
class ModularOracle:
 def __init__(self,oracle,field):
  self.exact=oracle;self.Q=field;self.W=oracle.W;self.sym=oracle.sym;self.root=oracle.root
 def __getattr__(self,name):return getattr(self.exact,name)
 @lru_cache(maxsize=200000)
 def component(self,sid,ci,si,mon):
  return tuple((i,self.Q.parse(q)) for i,q in self.exact.component(sid,ci,si,mon))
