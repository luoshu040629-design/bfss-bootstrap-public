"""Real multiquadratic arithmetic. Signs use rational enclosures of radicals."""
from functools import lru_cache
from math import gcd,isqrt
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q

class K:
    __slots__=('terms',)
    def __init__(self,value=0):
        if isinstance(value,K):self.terms=value.terms
        elif isinstance(value,dict):self.terms=tuple(sorted((int(d),Q(v)) for d,v in value.items() if v))
        else:self.terms=((1,Q(value)),) if value else ()
    def __bool__(self):return bool(self.terms)
    def __hash__(self):return hash(self.terms)
    def __eq__(self,o):return self.terms==K(o).terms
    def __neg__(self):return K({d:-v for d,v in self.terms})
    def __add__(self,o):
        o=K(o)
        if not self:return o
        if not o:return self
        d=dict(self.terms)
        for r,v in o.terms:d[r]=d.get(r,0)+v
        return K(d)
    __radd__=__add__
    def __sub__(self,o):return self+-K(o)
    def __rsub__(self,o):return K(o)+-self
    def __mul__(self,o):
        o=K(o)
        if not self or not o:return K()
        d={}
        for a,x in self.terms:
            for b,y in o.terms:
                g=gcd(a,b);r=a//g*(b//g);d[r]=d.get(r,0)+x*y*g
        return K(d)
    __rmul__=__mul__
    def inverse(self):
        if not self:raise ZeroDivisionError
        if len(self.terms)==1:
            d,v=self.terms[0];return K({d:1/(v*d)})
        r=next(d for d,v in self.terms if d!=1)
        p=next(p for p in range(2,isqrt(r)+1) if r%p==0) if any(r%p==0 for p in range(2,isqrt(r)+1)) else r
        a=K({d:v for d,v in self.terms if d%p});b=K({d//p:v for d,v in self.terms if not d%p})
        denominator=a*a-p*b*b
        return (a-K({p:1})*b)*denominator.inverse()
    def __truediv__(self,o):return self*K(o).inverse()
    def __rtruediv__(self,o):return K(o)*self.inverse()
    def __pow__(self,n):
        if n<0:return self.inverse()**(-n)
        z=K(1);v=self
        while n:
            if n&1:z=z*v
            v=v*v;n//=2
        return z
    def __float__(self):return sum(float(v)*d**.5 for d,v in self.terms)
    def encode(self):return [[d,str(v)] for d,v in self.terms]
    @classmethod
    def decode(cls,a):return cls({int(d):Q(v) for d,v in a})
    def sign(self):
        if not self:return 0
        if len(self.terms)==1:return 1 if self.terms[0][1]>0 else -1
        bits=32
        while True:
            lo=Q(0);hi=Q(0);scale=1<<bits
            for d,v in self.terms:
                a,b=radical_enclosure(d,bits)
                lo+=v*(a if v>0 else b);hi+=v*(b if v>0 else a)
            if lo>0:return 1
            if hi<0:return -1
            # Distinct squarefree radicals are linearly independent over Q.
            # Thus a canonical nonzero K has a nonzero value.
            bits*=2
    def __repr__(self):return str(self.encode())

@lru_cache(maxsize=16384)
def radical_enclosure(d,bits):
    scale=1<<bits;r=isqrt(d<<(2*bits));a=Q(r,scale)
    return a,a if r*r==d<<(2*bits) else Q(r+1,scale)

def rational_sqrt(q):
    import sympy as sp
    q=Q(q)
    if q<0:raise ValueError('Non-real coefficient')
    if not q:return K()
    n=int(q.numerator);den=int(q.denominator);squarefree=1;factor=1
    for p,e in sp.factorint(n*den).items():
        factor*=int(p)**(int(e)//2)
        if e%2:squarefree*=int(p)
    return K({squarefree:Q(factor,den)})

@lru_cache(maxsize=32768)
def parse_mathematica_exact(text):
    import sympy as sp
    from sympy.parsing.mathematica import parse_mathematica
    def convert(e):
        if e.is_Rational:return K(Q(int(e.p),int(e.q)))
        if e.func is sp.Add:return sum((convert(v) for v in e.args),K())
        if e.func is sp.Mul:
            z=K(1)
            for v in e.args:z=z*convert(v)
            return z
        if e.func is sp.Pow:
            a,b=e.args
            if b.is_Integer:return convert(a)**int(b)
            if a.is_Rational and b.is_Rational and b.q==2:
                return rational_sqrt(Q(int(a.p),int(a.q)))**int(b.p)
        raise ValueError('Unsupported exact algebraic coefficient: '+str(e))
    return convert(parse_mathematica(text))

def exact_ldl_psd(matrix):
    a=[[K(v) for v in row] for row in matrix];n=len(a);rank=0
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(i)):return dict(passed=False,reason='not symmetric')
    for k in range(n):
        p=a[k][k];s=p.sign()
        if s<0:return dict(passed=False,pivot=k,reason='negative pivot',value=p.encode())
        if s==0:
            if any(a[i][k] for i in range(k+1,n)):return dict(passed=False,pivot=k,reason='nonzero null-row entry')
            continue
        rank+=1;inv=p.inverse()
        for i in range(k+1,n):
            if not a[i][k]:continue
            f=a[i][k]*inv
            for j in range(i,n):a[j][i]=a[i][j]=a[j][i]-f*a[j][k]
    return dict(passed=True,rank=rank,dimension=n)
