"""Sparse exact multiquadratic arithmetic over Q(x2), with specialization guards."""
import json,math
from sympy import QQ
from sympy.polys.fields import field
F,X=field('x2',QQ)
ONE={1:F.one};MINUS={1:-F.one};guards={}

def qencode(value):
 return {key:[[powers[0],str(q.numerator),str(q.denominator)] for powers,q in sorted(poly.to_dict().items())] for key,poly in [('Numerator',value.numer),('Denominator',value.denom)]}
def qdecode(value):
 parts=[]
 for key in ['Numerator','Denominator']:
  parts.append(sum((F(QQ(int(n),int(d)))*X**int(k) for k,n,d in value[key]),F.zero))
 assert parts[1];return parts[0]/parts[1]
def encode(value):return [[d,qencode(q)] for d,q in sorted(value.items()) if q]
def decode(value):return {int(d):qdecode(q) for d,q in value if qdecode(q)}
def native(value):return {int(d):F(QQ(int(n),int(den))) for d,n,den in value if int(n)}
def add(a,b,sign=1):
 out=dict(a)
 for d,q in b.items():
  v=out.get(d,F.zero)+sign*q
  if v:out[d]=v
  else:out.pop(d,None)
 return out
def mul(a,b):
 out={}
 for d,q in a.items():
  for e,t in b.items():
   g=math.gcd(d,e);rad=d//g*(e//g);v=out.get(rad,F.zero)+q*t*g
   if v:out[rad]=v
   else:out.pop(rad,None)
 return out
def factor(n):
 p=2
 while p*p<=n:
  if n%p==0:return p
  p+=1 if p==2 else 2
 return n
def inv(a,record=True):
 assert a,'zero field divisor'
 if record:
  encoded=encode(a);guards[json.dumps(encoded,separators=(',',':'))]=encoded
 if len(a)==1:
  d,q=next(iter(a.items()));return {d:1/(q*d)}
 prime=factor(next(d for d in a if d!=1));conjugate={d:(-q if d%prime==0 else q) for d,q in a.items()};norm=mul(a,conjugate)
 assert all(d%prime for d in norm);result=mul(conjugate,inv(norm,False));assert mul(a,result)==ONE;return result
def scaled(target,source,scale):
 for m,c in source.items():
  v=add(target.get(m,{}),mul(c,scale))
  if v:target[m]=v
  else:target.pop(m,None)
def multiply(a,b):
 out={}
 for m,c in a.items():
  for n,v in b.items():scaled(out,{tuple(sorted(m+n)):mul(c,v)},ONE)
 return out
def substitute(poly,mapping):
 out={}
 for monomial,c in poly.items():
  value={():c}
  for j in monomial:value=multiply(value,mapping.get(j,{(j,):ONE}))
  scaled(out,value,ONE)
 return out
def symbolic(poly,xcoordinate):
 result={}
 for term in poly:
  m=tuple(term['Factors']);power=m.count(xcoordinate);remaining=tuple(j for j in m if j!=xcoordinate)
  scaled(result,{remaining:mul(native(term['Coefficient']),{1:X**power})},ONE)
 return result
def encode_poly(poly):return [dict(Factors=list(m),Coefficient=encode(c)) for m,c in sorted(poly.items())]
def decode_poly(poly):return {tuple(t['Factors']):decode(t['Coefficient']) for t in poly}
def affine_map(equations):
 basis={};witnesses=[]
 for ordinal,source in enumerate(equations):
  row=dict(source);assert all(len(m)<=1 for m in row)
  while row:
   columns=sorted(m[0] for m in row if m)
   if not columns:raise ArithmeticError('nonzero parameter-only constraint: '+json.dumps(encode_poly(row)))
   pivot=columns[0];scale=row[(pivot,)]
   if pivot not in basis:
    inverse=inv(scale);basis[pivot]={m:mul(c,inverse) for m,c in row.items()};witnesses.append(ordinal);break
   scaled(row,basis[pivot],mul(MINUS,scale))
 mapping={}
 for pivot,row in sorted(basis.items(),reverse=True):
  tail={m:c for m,c in row.items() if m!=(pivot,)};mapping[pivot]={m:mul(MINUS,c) for m,c in substitute(tail,mapping).items()}
 assert all(not substitute(row,mapping) for row in equations)
 return mapping,witnesses
def reduce_products(identities,objective):
 equations=[p for p in identities if p and all(len(m)<=1 for m in p)];previous=-1
 for iteration in range(12):
  mapping,witness=affine_map(equations);obj=substitute(objective,mapping);ksquare=multiply(obj,obj);highk={m:c for m,c in ksquare.items() if len(m)==2};remaining=[substitute(p,mapping) for p in identities];squares=[];scales=[]
  fresh=[p for p in remaining if p and all(len(m)<=1 for m in p)]
  if fresh:
   assert len(mapping)>previous,'new affine product identities made no symbolic progress';previous=len(mapping);equations.extend(fresh);continue
  for poly in remaining:
   if not poly:scales.append({});continue
   high={m:c for m,c in poly.items() if len(m)==2}
   if not high:raise AssertionError('affine identity remained after exact symbolic elimination')
   if not highk:raise ArithmeticError('K has no quadratic form for remaining product identities')
   leading=min(highk);scale=mul(high.get(leading,{}),inv(highk[leading]));assert scale,'quadratic form not proportional to K squared'
   residual=dict(poly);scaled(residual,ksquare,mul(MINUS,scale));assert all(len(m)<=1 for m in residual),'independent quadratic form remains'
   square={m:mul(c,mul(MINUS,inv(scale))) for m,c in residual.items()};squares.append(square);scales.append(scale)
  differences=[]
  for square in squares[1:]:
   diff=dict(square);scaled(diff,squares[0],MINUS)
   if diff:differences.append(diff)
  if not differences:
   square=squares[0] if squares else None
   if square is not None:
    reference=dict(ksquare);scaled(reference,square,MINUS)
   else:reference={}
   assert all(poly=={m:mul(c,scale) for m,c in reference.items() if mul(c,scale)} for poly,scale in zip(remaining,scales))
   return dict(Mapping=mapping,Objective=obj,Square=square,IdentityScales=scales,Rank=len(mapping),Iterations=iteration+1,AffineEquations=equations,SelectedEquationOrdinals=witness)
  assert len(mapping)>previous,'symbolic square equalization made no progress';previous=len(mapping);equations.extend(differences)
 raise RuntimeError('symbolic product elimination did not stabilize')

def evaluate(coefficient,value):
 """Exact native radical coefficient at a rational x2; reject poles."""
 from fractions import Fraction
 value=Fraction(value);out={}
 for d,c in coefficient.items():
  def ev(poly):return sum((Fraction(int(q.numerator),int(q.denominator))*value**powers[0] for powers,q in poly.to_dict().items()),Fraction(0))
  denominator=ev(c.denom)
  if not denominator:raise ArithmeticError('specialization lies on a symbolic denominator zero')
  v=ev(c.numer)/denominator
  if v:out[d]=v
 return out
