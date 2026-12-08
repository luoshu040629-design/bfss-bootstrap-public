"""Exact Q(i,sqrt(2)) arithmetic; physical conjugation is explicit."""
from fractions import Fraction as F
ZERO=(F(0),)*4
ONE=(F(1),F(0),F(0),F(0))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def scale(a,s):return tuple(s*x for x in a)
def conj(a):return a[0],a[1],-a[2],-a[3]
def real_product(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def mul(a,b):
    rr=real_product(a[:2],b[:2]);ii=real_product(a[2:],b[2:]);ri=real_product(a[:2],b[2:]);ir=real_product(a[2:],b[:2])
    return rr[0]-ii[0],rr[1]-ii[1],ri[0]+ir[0],ri[1]+ir[1]
def parse(a):return tuple(F(v) for v in a)
def serial(a):return [str(x) for x in a]
def from_surd(c):
    a=list(ZERO)
    for k,name in [(0,'Real'),(2,'Imaginary')]:
        r=c[name];q=F(int(r['Numerator']),int(r['Denominator']));ps=r['SquareClassPrimes']
        assert ps in ([],[2]),('coefficient outside Q4',r)
        a[k+len(ps)]=q
    return tuple(a)
def embed(a,f,dagger=False):
    if dagger:a=conj(a)
    def rational(q):return q.numerator*pow(q.denominator,f.p-2,f.p)%f.p
    real=f.add((rational(a[0]),0),f.mul((rational(a[1]),0),f.root(2)))
    imag=f.add((rational(a[2]),0),f.mul((rational(a[3]),0),f.root(2)))
    return f.add(real,f.mul((f.ip,0),imag))

# Verify the defining multiplication table independently of tuple slicing.
for _a in range(4):
    for _b in range(4):
        _u=tuple(F(int(k==_a)) for k in range(4));_v=tuple(F(int(k==_b)) for k in range(4))
        _ip=(_a//2)+(_b//2);_rp=(_a%2)+(_b%2)
        _target=(_ip%2)*2+(_rp%2);_factor=(-1)**(_ip//2)*2**(_rp//2)
        assert mul(_u,_v)==tuple(F(_factor if k==_target else 0) for k in range(4))
