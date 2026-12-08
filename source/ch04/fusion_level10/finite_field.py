"""Exact reductions of real multiquadratic coefficients into F_p^2.

Real square roots can reduce outside F_p. Their field Frobenius is NOT
physical complex conjugation. Complex coefficients are therefore supplied
as separately encoded real and imaginary parts, with dagger evaluated by
negating the imaginary part before embedding.
"""
def prime32(p):
    if p<3 or p>=2**32 or p%2==0:return False
    d=p-1;s=0
    while d%2==0:s+=1;d//=2
    for a in (2,3,5,7,11):
        if a>=p:continue
        x=pow(a,d,p)
        if x in (1,p-1):continue
        for _ in range(s-1):
            x=x*x%p
            if x==p-1:break
        else:return False
    return True

def sqrt_mod(a,p):
    a%=p
    if not a:return 0
    if pow(a,(p-1)//2,p)!=1:raise ValueError('not a square in the prime field')
    q=p-1;s=0
    while q%2==0:q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1:z+=1
    c=pow(z,q,p);x=pow(a,(q+1)//2,p);t=pow(a,q,p);m=s
    while t!=1:
        u=t;i=0
        while u!=1:
            u=u*u%p;i+=1
            if i>=m:raise ArithmeticError('Tonelli-Shanks invariant')
        b=pow(c,2**(m-i-1),p);x=x*b%p;t=t*b*b%p;c=b*b%p;m=i
    return min(x,p-x)

class QuadraticField:
    def __init__(self,p):
        if not prime32(p) or p%4!=1:raise ValueError('prime p=1 mod 4 required')
        self.p=p;self.d=2
        while pow(self.d,(p-1)//2,p)!=p-1:self.d+=1
        self.ip=sqrt_mod(p-1,p);self.roots={}
    def add(self,x,y):return ((x[0]+y[0])%self.p,(x[1]+y[1])%self.p)
    def neg(self,x):return (-x[0]%self.p,-x[1]%self.p)
    def mul(self,x,y):
        p=self.p
        return ((x[0]*y[0]+self.d*x[1]*y[1])%p,(x[0]*y[1]+x[1]*y[0])%p)
    def inv(self,x):
        p=self.p;norm=(x[0]*x[0]-self.d*x[1]*x[1])%p
        if not norm:raise ZeroDivisionError('zero in F_p^2')
        z=pow(norm,p-2,p);return x[0]*z%p,-x[1]*z%p
    def root(self,q):
        if q in self.roots:return self.roots[q]
        p=self.p;a=q%p
        if not a:raise ValueError('ramified prime: a required radicand vanished')
        if pow(a,(p-1)//2,p)==1:r=(sqrt_mod(a,p),0)
        else:r=(0,sqrt_mod(a*pow(self.d,p-2,p)%p,p))
        assert self.mul(r,r)==(a,0)
        self.roots[q]=r;return r
    def real_surd(self,record):
        n=int(record['Numerator']);d=int(record['Denominator']);p=self.p
        if d%p==0:raise ValueError('prime divides a coefficient denominator')
        z=(n*pow(d,p-2,p)%p,0)
        for q in record['SquareClassPrimes']:z=self.mul(z,self.root(int(q)))
        return z
    def coefficient(self,record,dagger=False):
        a=self.real_surd(record['Real']);b=self.real_surd(record['Imaginary'])
        return self.add(a,self.mul(((-self.ip if dagger else self.ip)%self.p,0),b))
    def matmul(self,a,b):
        """Integer arrays of shape (2,m,k), with overflow checked before dot."""
        import numpy as np
        a=np.asarray(a,dtype=np.int64);b=np.asarray(b,dtype=np.int64);p=self.p
        if a.ndim!=3 or b.ndim!=3 or a.shape[0]!=2 or b.shape[0]!=2 or a.shape[2]!=b.shape[1]:raise ValueError('matrix dimensions')
        if (a<0).any() or (a>=p).any() or (b<0).any() or (b>=p).any():raise ValueError('canonical residues required')
        if a.shape[2]*(p-1)**2>np.iinfo(np.int64).max//2:raise OverflowError('split the contraction dimension into exact modular chunks')
        ac=a[0].dot(b[0])%p;bd=a[1].dot(b[1])%p
        ad=a[0].dot(b[1])%p;bc=a[1].dot(b[0])%p
        return np.stack(((ac+self.d*bd)%p,(ad+bc)%p))
