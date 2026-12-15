"""Four split embeddings for left Ward coefficients, including physical adjoint.

Frozen CG/row-array coefficients and tiny canonical contraction factors are
read exactly once. Recursive row coefficients and Ward accumulations are
computed in F_p, without reconstructing the exact coefficient first.
"""
from functools import lru_cache
from types import SimpleNamespace
try:
 from .high_ward_modular_source import SplitField,Residues
 from .high_ward_coefficient_oracle import CoefficientOracle
 from .high_ward_local_action_projection import LocalActionProjection
except ImportError:
 from high_ward_modular_source import SplitField,Residues
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_local_action_projection import LocalActionProjection

class FourSplitField(SplitField):
 def __init__(self,prime,root2,imaginary):
  super().__init__(prime,root2,imaginary)
  self.ZERO=Residues((0,0,0,0));self.ONE=Residues((1,1,1,1))
 @lru_cache(maxsize=200000)
 def embedding(self,q):
  a,b,c,d=map(self.rational,q);p=self.p;r=self.root2;t=self.imaginary
  return Residues(((a+r*b+t*(c+r*d))%p,(a+r*b-t*(c+r*d))%p,
                   (a-r*b+t*(c-r*d))%p,(a-r*b-t*(c-r*d))%p))
 def parse(self,q):
  if isinstance(q,Residues):
   assert len(q)==4,'Four embeddings are required for characteristic-zero reconstruction'
   return q
  if not isinstance(q,(tuple,list)):return Residues((self.rational(q),)*4)
  assert len(q)==4
  return self.embedding(tuple(q))
 def conj(self,a):
  a=self.parse(a);return Residues((a[1],a[0],a[3],a[2]))
 def inv(self,a):
  a=self.parse(a)
  if not all(a):raise ZeroDivisionError('A split embedding is singular at this prime')
  return Residues(tuple(pow(x,-1,self.p) for x in a))
 def coefficients(self,a):
  """Invert all four embeddings to residues of 1,sqrt(2),i,i*sqrt(2)."""
  assert len(a)==4
  u,v,w,z=a;p=self.p;r=self.root2;t=self.imaginary
  inv4=pow(4,-1,p)
  return ((u+v+w+z)*inv4%p,(u+v-w-z)*inv4*pow(r,-1,p)%p,
          (u-v+w-z)*inv4*pow(t,-1,p)%p,(u-v-w+z)*inv4*pow(r*t,-1,p)%p)
 def clear(self):
  self.embedding.cache_clear();self.rational.cache_clear()

class RecursiveModularOracle(CoefficientOracle):
 def __init__(self,exact,field,typed_coefficients=False):
  # Metadata and fixed rational arrays are shared; coefficient arithmetic is
  # dispatched through self.Q and recursively through this instance.
  self.__dict__.update(exact.__dict__);self.exact=exact;self.Q=field
  self.weight=exact.weight;self.rep_weight=exact.rep_weight;self.weight_indices=exact.weight_indices;self.columns=exact.columns
  self.typed_coefficients=typed_coefficients
  if typed_coefficients:
   try:from .high_ward_typed_symbols import TypedSymbols
   except ImportError:from high_ward_typed_symbols import TypedSymbols
   self.sym=TypedSymbols(exact.sym,field)
   self.reverse={name:{j:tuple((ci,si,field.parse(q)) for ci,si,q in rows) for j,rows in table.items()} for name,table in exact.reverse.items()}
   self.columns=lru_cache(maxsize=10000)(CoefficientOracle.columns.__wrapped__.__get__(self))
  self.component=lru_cache(maxsize=200000)(type(self).component.__get__(self))
  self.prefix_components=lru_cache(maxsize=150000)(type(self).prefix_components.__get__(self))
 def component(self,*args):return CoefficientOracle.component.__wrapped__(self,*args)
 def prefix_components(self,*args):return CoefficientOracle.prefix_components.__wrapped__(self,*args)
 def dagger_preimage(self,mon):
  before,phase=self.exact.dagger_preimage(mon);return before,self.Q.parse(phase)
 def clear(self):
  self.component.cache_clear();self.prefix_components.cache_clear()
  if self.typed_coefficients:self.columns.cache_clear();self.sym.clear()

class ModularBoundaryFactory:
 """Share structural star/reverse indices across primes, never mutable fields."""
 def __init__(self,function):
  self.function=function;self.engine=function.E
  self.reverse=[]
  for index in self.engine.local_projection.reverse:
   self.reverse.append(SimpleNamespace(coefficient=lru_cache(maxsize=12000)(index.coefficient)))
 def __call__(self,field):
  exact=self.engine;oracle=RecursiveModularOracle(exact.oracle,field,typed_coefficients=getattr(self.function,'typed_coefficients',False))
  engine=SimpleNamespace(Q=field,oracle=oracle,W=exact.W,sym=exact.sym,by_id=exact.by_id,kernel=exact.kernel)
  projection=object.__new__(LocalActionProjection)
  projection.E=engine;projection.O=oracle;projection.Q=field;projection.sym=exact.sym;projection.reverse=self.reverse
  engine.local_projection=projection
  function=object.__new__(type(self.function));function.__dict__.update(self.function.__dict__)
  function.E=engine;function.O=oracle;function.Q=field
  # The existing right-star indices contain exact structural unit products,
  # shared across primes. Their coefficients are embedded only when used.
  return function
