"""Continuous-frequency, interval-arithmetic certificates for inverse-square-moment bounds.

No sampled-frequency inequality is accepted as a certificate. All stationary
points are enclosed by a Rolle chain starting from exact polynomial root isolation.
Exact rational positive atomic measures independently check the relaxed moment
problem and the primal-dual gap. This does not certify the literature inputs.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
import json,sys
import sympy as sp
import mpmath as mp

if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/inverse_square'
mp.mp.dps=125;mp.iv.dps=115
M=mp.mpf;IV=mp.iv

def mf(q):return M(q.numerator)/q.denominator
def ivf(q):return IV.mpf(q.numerator)/q.denominator
def lo(v):return mp.make_mpf(v._mpi_[0])
def hi(v):return mp.make_mpf(v._mpi_[1])
def txt(v,n=100):return mp.nstr(v,n)
def iv(a,b=None):return IV.mpf([str(a),str(a if b is None else b)])
def sign(v):return 1 if v>0 else -1 if v<0 else 0
def decimal_out(v,up=False):
    sg,man,e,_=v._mpf_;q=F(-man if sg else man)*F(2)**e
    with localcontext() as ctx:
        ctx.prec=250;d=Decimal(q.numerator)/Decimal(q.denominator)
        return str(d.quantize(Decimal(1).scaleb(d.adjusted()-94),rounding=ROUND_CEILING if up else ROUND_FLOOR))

def root3(q):
    scale=10**110;l,h=0,100*scale
    while h-l>1:
        z=(l+h)//2
        if z**3*q.denominator<q.numerator*scale**3:l=z
        else:h=z
    return F(l,scale),F(h,scale)

CL,CU=root3(F(2))
R2L,R2U=root3(F('8.074275')**2*8*F('800.628'))
VL=F('9.9790178')/56+F(1,32);VU=F('9.9791790')/56+F(1,32)
BL=F('8.074159')/(72*CU**2);BU=F('8.074275')/(72*CL**2)
SL=F('17.112328')/(16*CU);SU=F('17.112636')/(16*CL)
TU=(8*R2U-18*F('17.112328'))/(6336*CL)
BOX={'V_lower':VL,'V_upper':VU,'B_lower':BL,'B_upper':BU,'S_lower':SL,'S_upper':SU,'T_upper':TU}

y=sp.symbols('y')
POLY={}
TURNS={}
for r in [2,3]:
    pol=y**r
    POLY[r]=[]
    for k in range(4):
        POLY[r].append(sp.lambdify(y,pol,'mpmath'))
        if k<3:pol=sp.expand(sp.diff(pol,y)-2*y*pol)
    rr=sp.Poly(pol,y).intervals(eps=sp.Rational(1,10**95))
    TURNS[r]=[(F(a),F(b)) for (a,b),mult in rr if a>0]
    assert all(mult==1 for (a,b),mult in rr)

def bisect(fun,a,b):
    fa,fb=fun(a),fun(b);assert fa*fb<0
    while b-a>M('1e-82'):
        z=(a+b)/2;fz=fun(z)
        if fz==0:return z-M('1e-83'),z+M('1e-83')
        if fa*fz<0:b=z;fb=fz
        else:a=z;fa=fz
    return a,b

def isolate(fun,critical,tail_sign):
    nodes=[M(0)]+[(a+b)/2 for a,b in critical];roots=[]
    for a,b in zip(nodes,nodes[1:]):
        va,vb=fun(a),fun(b)
        assert va!=0 or a==0
        assert vb!=0
        if va*vb<0:roots.append(bisect(fun,a,b))
    a=nodes[-1];va=fun(a)
    if sign(va)*tail_sign<0:
        b=max(a+1,2*a)
        while sign(fun(b))!=tail_sign:b*=2
        roots.append(bisect(fun,a,b))
    return roots

def certify(alpha,a,b,p,sig):
    # All coefficients are finite decimal rationals; the serialized values are
    # the actual coefficients of the certificate.
    alpha,a,b=[M(txt(v)) for v in [alpha,a,b]]
    assert alpha>0 and a<0 and b>0
    r=p+1
    def hh(v,k=0):
        poly=alpha+a*v+b*v*v if k==0 else a+2*b*v if k==1 else 2*b
        return poly+POLY[r][k](v)*mp.exp(-v*v)
    def ih(v,k=0,al=alpha):
        poly=iv(al)+iv(a)*v+iv(b)*v*v if k==0 else iv(a)+2*iv(b)*v if k==1 else 2*iv(b)
        return poly+POLY[r][k](v)*IV.exp(-v*v)
    critical=[(mf(x),mf(z)) for x,z in TURNS[r]]
    for (l,h) in critical:
        v=ih(iv(l,h),2);assert lo(v)>0 or hi(v)<0
    second=isolate(lambda v:hh(v,2),critical,1)
    for l,h in second:
        assert all(h<aa or l>bb for aa,bb in critical)
        vl,vh=ih(iv(l),2),ih(iv(h),2)
        assert hi(vl)<0<lo(vh) or hi(vh)<0<lo(vl)
        v=ih(iv(l,h),1);assert lo(v)>0 or hi(v)<0
    first=isolate(lambda v:hh(v,1),second,1)
    for l,h in first:
        assert all(h<aa or l>bb for aa,bb in second)
        vl,vh=ih(iv(l),1),ih(iv(h),1)
        assert hi(vl)<0<lo(vh) or hi(vh)<0<lo(vl)
    minimum=min([alpha]+[lo(ih(iv(l,h))) for l,h in first])
    padding=max(M(0),-minimum)+M('1e-45')
    padded=M(txt(alpha+padding))
    values=[lo(ih(iv(l,h),al=padded)) for l,h in first]
    assert padded>0 and min(values)>0
    cost=iv(padded)*ivf(TU/F(str(sig))**2)+iv(a)*ivf(BL/F(str(sig)))+iv(b)*ivf(VU)
    if p==2:cost/=ivf(F(str(sig)))
    bound=-hi(cost)
    cert={'alpha':txt(padded),'a':txt(a),'b':txt(b),'c':'0','p':p,'TargetSign':-1,
          'PolynomialThirdDerivative':str(sp.expand(sp.diff(y**r*sp.exp(-y*y),y,3)/sp.exp(-y*y))),
          'ThirdDerivativeCriticalRootBracketsRational':[[str(a),str(b)] for a,b in TURNS[r]],
          'SecondDerivativeRoots':[[txt(a),txt(b)] for a,b in second],
          'StationaryRoots':[[txt(a),txt(b)] for a,b in first],
          'MinimumStationaryIntervalLower':txt(min(values+[padded])),
          'ContinuousPositiveHalfAxisPassed':True,'Padding':txt(padded-alpha)}
    return decimal_out(bound),cert

def primal(x,sig,p):
    # Four exact moment equations are closed with three positive atoms; the
    # third frequency is very large and carries the unused first moment.
    sf=F(str(sig));V=VU;B=BL/sf;T=TU/sf**2;S=sf*SU
    q=B/V;t=T/V;m=S/V
    r1=1/F(txt(x));r3=F(1,10**48)
    r2=(q*(r1+r3)-r1*r3-t)/(r1+r3-q-r1*r3*m)
    rr=[r1,r2,r3];atoms=[]
    for i,ri in enumerate(rr):
        rj,rk=[rr[j] for j in range(3) if j!=i]
        wi=V*(t-q*(rj+rk)+rj*rk)/((ri-rj)*(ri-rk))
        atoms.append((1/ri,wi))
    assert all(z>0 and w>0 for z,w in atoms)
    assert sum(w for z,w in atoms)==V
    assert sum(w/z for z,w in atoms)==B
    assert sum(w/z**2 for z,w in atoms)==T
    assert sum(w*z for z,w in atoms)==S
    obj=IV.mpf(0)
    for z,w in atoms:
        zv=ivf(z);obj+=ivf(w)*zv**(p-1)*IV.exp(-zv*zv)
    if p==2:obj/=ivf(sf)
    return atoms,obj

def solve(entry):
    sig=M(str(entry['sigma']));p=entry['p'];r=p+1
    V=mf(VU);q=mf(BL)/sig/V;t=mf(TU)/sig**2/V
    variance=t-q*q
    def z_of(x):return 1/(q-variance/(1/x-q))
    def objective(x):
        z=z_of(x);r1=1/x;r2=1/z;w=V*(q-r2)/(r1-r2)
        return w*x**(p-1)*mp.exp(-x*x)+(V-w)*z**(p-1)*mp.exp(-z*z)
    seed=M(str(entry['contacts'][0]))
    x=mp.findroot(lambda x:mp.diff(objective,x),(seed*M('.995'),seed*M('1.005')),tol=M('1e-100'),maxsteps=150)
    z=z_of(x);assert 0<x<z
    mat=mp.matrix([[1,x,x*x],[0,1,2*x],[1,z,z*z]])
    rhs=mp.matrix([-x**r*mp.exp(-x*x),-POLY[r][1](x)*mp.exp(-x*x),-z**r*mp.exp(-z*z)])
    alpha,a,b=mp.lu_solve(mat,rhs)
    assert abs(a+2*b*z+POLY[r][1](z)*mp.exp(-z*z))<M('1e-90')
    bound,cert=certify(alpha,a,b,p,sig)
    atoms,obj=primal(x,sig,p)
    gap=hi(obj-IV.mpf(bound));assert 0<gap<M('1e-35'),gap
    return {'sigma':str(entry['sigma']),'component':'P' if p==1 else 'E','VerifiedLowerBound':bound,
            'PrimalObjectiveInterval':[decimal_out(lo(obj)),decimal_out(hi(obj),True)],
            'DualityGapUpper':decimal_out(gap,True),'DualCertificate':cert,
            'PrimalAtomsRational':[{'ScaledFrequency':str(z),'Weight':str(w)} for z,w in atoms],
            'ContactFrequencies':[txt(x/sig),txt(z/sig)],
            'MomentConstraintsVerifiedExactly':True}

def main():
    rows=[]
    for entry in json.loads((R/'exploration.json').read_text()):
        if entry['side']!='lower':continue
        row=solve(entry);rows.append(row)
        print(json.dumps({k:row[k] for k in ['sigma','component','VerifiedLowerBound','DualityGapUpper']}),flush=True)
        data={'Results':rows,'ExactRationalOuterMomentBox':{k:str(v) for k,v in BOX.items()},
              'InputIntervalsDecimal':{k:decimal_out(mf(v),up=k.endswith('upper')) for k,v in BOX.items()},
              'R2BLUpper':decimal_out(mf(R2U),True),'ArithmeticDigits':mp.mp.dps,'IntervalDigits':mp.iv.dps,
              'AllContinuousCertificatesPassed':all(z['DualCertificate']['ContinuousPositiveHalfAxisPassed'] for z in rows),
              'Scope':'Conditional on the current/quadrupole spectral identity and published BL Table 2 intervals. Optimality is for the outer moment box, not the complete BFSS constraints.'}
        (R/'verified-results.json').write_text(json.dumps(data,indent=2),encoding='utf-8')

if __name__=='__main__':main()
