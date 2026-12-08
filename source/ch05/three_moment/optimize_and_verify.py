"""Three-moment response optimization with continuous-frequency certificates.

Each dual is checked through all stationary points of a quadratic-minus-
Gaussian polynomial. Rolle partitions come from the two exact positive roots
of its third derivative. Interval arithmetic encloses the root values.
Matching positive atomic measures give a separate primal bound.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
import json
import mpmath as mp

R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/three_moment'
mp.mp.dps=110
mp.iv.dps=100
M=mp.mpf
IV=mp.iv

def mfrac(q):return M(q.numerator)/q.denominator
def ifrac(q):return IV.mpf(q.numerator)/q.denominator
def lower(v):return mp.make_mpf(v._mpi_[0])
def upper(v):return mp.make_mpf(v._mpi_[1])
def txt(v,n=85):return mp.nstr(v,n)
def outward_text(v,up=False):
    sign,man,exponent,_=v._mpf_
    rational=F(-man if sign else man)*F(2)**exponent
    with localcontext() as ctx:
        ctx.prec=200
        value=Decimal(rational.numerator)/Decimal(rational.denominator)
        step=Decimal(1).scaleb(value.adjusted()-84)
        return str(value.quantize(step,rounding=ROUND_CEILING if up else ROUND_FLOOR))
def sgn(v):return 1 if v>0 else -1 if v<0 else 0
def interval(a,b=None):return IV.mpf([str(a),str(a if b is None else b)])
def exact_string(v):return mp.mpf(txt(v))

# Rational outward bounds on 2^(1/3), independent of mpmath root rounding.
scale=10**100;lo,hi=scale,2*scale
while hi-lo>1:
    mid=(lo+hi)//2
    if mid**3<2*scale**3:lo=mid
    else:hi=mid
cube_lo,cube_hi=F(lo,scale),F(hi,scale)
VL=F('9.9790178')/56+F(1,32)
VU=F('9.9791790')/56+F(1,32)
SU=F(9,4)*F('17.112636')/(36*cube_lo)
BU=F('8.074275')/(72*cube_lo**2)

def fp(y,p):return y**(p-1)*mp.exp(-y*y)
def polynomial(y,p,k):
    if k==0:return y**p
    if k==1:return (1-2*y*y) if p==1 else (2*y-2*y**3)
    if k==2:return (4*y**3-6*y) if p==1 else (4*y**4-10*y*y+2)
    raise ValueError(k)

def bracket_root(fun,a,b):
    va,vb=fun(a),fun(b)
    assert va*vb<0,(a,b,va,vb)
    while b-a>M('1e-64'):
        z=(a+b)/2;v=fun(z)
        if v==0:
            a=z-M('1e-65');b=z+M('1e-65');break
        if va*v<0:b=z;vb=v
        else:a=z;va=v
    return a,b

def isolate(fun,critical,tail_sign):
    nodes=[M(0)]+[sum(z)/2 for z in critical]
    roots=[]
    for a,b in zip(nodes,nodes[1:]):
        va,vb=fun(a),fun(b)
        if va*vb<0:roots.append(bracket_root(fun,a,b))
        elif va==0 and a!=0:raise ArithmeticError('Degenerate turning-point root')
    a=nodes[-1];va=fun(a)
    if sgn(va)*tail_sign<0:
        b=max(a+1,2*a)
        while sgn(fun(b))!=tail_sign:b*=2
        roots.append(bracket_root(fun,a,b))
    return roots

def verified_dual(a,b,c,p,sign,sig):
    # Decimal coefficient strings are the actual certificate coefficients.
    a,b,c=map(exact_string,[a,b,c])
    assert a>=0 and c>=0
    assert c>0 or b>=0,'Wrong sign at infinity'
    def hh(y,k=0):
        if k==0:return a+b*y+c*y*y-sign*polynomial(y,p,0)*mp.exp(-y*y)
        if k==1:return b+2*c*y-sign*polynomial(y,p,1)*mp.exp(-y*y)
        return 2*c-sign*polynomial(y,p,2)*mp.exp(-y*y)
    def ih(y,k=0,aa=a):
        e=IV.exp(-y*y)
        if k==0:return interval(aa)+interval(b)*y+interval(c)*y*y-sign*polynomial(y,p,0)*e
        if k==1:return interval(b)+2*interval(c)*y-sign*polynomial(y,p,1)*e
        return 2*interval(c)-sign*polynomial(y,p,2)*e
    # H''' has exactly these two positive roots; exponential factors never vanish.
    if p==1:
        turn=[mp.sqrt((3-mp.sqrt(6))/2),mp.sqrt((3+mp.sqrt(6))/2)]
        exact_turn=[IV.sqrt((3-IV.sqrt(6))/2),IV.sqrt((3+IV.sqrt(6))/2)]
    else:
        turn=[mp.sqrt((9-mp.sqrt(33))/4),mp.sqrt((9+mp.sqrt(33))/4)]
        exact_turn=[IV.sqrt((9-IV.sqrt(33))/4),IV.sqrt((9+IV.sqrt(33))/4)]
    tbr=[(v-M('1e-75'),v+M('1e-75')) for v in turn]
    for (left,right),turn_iv in zip(tbr,exact_turn):
        assert left<lower(turn_iv)<=upper(turn_iv)<right
    for left,right in tbr:
        q=ih(interval(left,right),2)
        assert lower(q)>0 or upper(q)<0,'Ambiguous H second derivative at turning point'
    qtail=sgn(c) if c else -sign
    qroots=isolate(lambda y:hh(y,2),tbr,qtail)
    for left,right in qroots:
        assert all(right<aa or left>bb for aa,bb in tbr)
        # These intervals contain the entire possible turning point for H'.
        q=ih(interval(left,right),1)
        assert lower(q)>0 or upper(q)<0,'Ambiguous H first derivative at turning point'
        lval,rval=ih(interval(left),2),ih(interval(right),2)
        assert upper(lval)<0<lower(rval) or upper(rval)<0<lower(lval)
    dtail=sgn(c) if c else sgn(b) if b else sign
    droots=isolate(lambda y:hh(y,1),qroots,dtail)
    values=[]
    for left,right in droots:
        lval,rval=ih(interval(left),1),ih(interval(right),1)
        assert upper(lval)<0<lower(rval) or upper(rval)<0<lower(lval)
        values.append(ih(interval(left,right)))
    minimum=min([a]+[lower(v) for v in values])
    if c==0 and b==0:minimum=min(minimum,a)
    repair=max(M(0),-minimum)+M('1e-40')
    anew=exact_string(a+repair)
    final=[ih(interval(left,right),aa=anew) for left,right in droots]
    assert anew>=0 and all(lower(v)>0 for v in final)
    # The endpoints 0 and infinity are also nonnegative. Monotonicity between
    # isolated stationary points establishes the entire half-axis inequality.
    vcorner=VU if b>=0 else VL
    cost=interval(anew)*ifrac(BU/F(str(sig)))+interval(b)*ifrac(vcorner)+interval(c)*ifrac(F(str(sig))*SU)
    if p==2:cost/=ifrac(F(str(sig)))
    value=upper(cost) if sign==1 else -upper(cost)
    return value,{'a':txt(anew),'b':txt(b),'c':txt(c),'target_sign':sign,'p':p,'repair_a':txt(anew-a),'H_second_derivative_roots':[[txt(x),txt(y)] for x,y in qroots],'H_stationary_roots':[[txt(x),txt(y)] for x,y in droots],'MinimumStationaryIntervalLower':txt(min([anew]+[lower(v) for v in final])),'ContinuousHalfAxisPassed':True,'CoefficientAtInfinityNonnegative':True}

def atomic_measure(V,Sy,By,x=None,tail=False,constant=False):
    m,q=Sy/V,By/V
    if x is None:
        return [(m,V)]
    if tail:
        z=F(10)**36
        if constant:
            xx=F(txt(mp.sqrt(M('.5'))))
            w=V*(z-m)/(z-xx)
            return [(xx,w),(z,V-w)]
        xx=(z-m)/(q*z-1)
    else:
        xx=F(txt(x));z=(m-xx)/(1-q*xx)
    w=V*(z-m)/(z-xx)
    return [(xx,w),(z,V-w)]

def check_primal(atoms,V,Sy,By,p,sig):
    assert all(x>0 and w>0 for x,w in atoms)
    assert sum(w for x,w in atoms)==V
    assert sum(x*w for x,w in atoms)==Sy
    assert sum(w/x for x,w in atoms)<=By
    obj=IV.mpf(0)
    for x,w in atoms:
        y=ifrac(x);obj+=ifrac(w)*y**(p-1)*IV.exp(-y*y)
    if p==2:obj/=ifrac(F(str(sig)))
    return obj

def solve(entry):
    sig=M(str(entry['sigma']));p=entry['p'];sign=1 if entry['side']=='upper' else -1
    SF=F(str(sig))*SU;BF=BU/F(str(sig))
    # In the upper dual, b>=0 selects VU and b<0 selects VL.
    VF=VU if entry['b']>=0 else VL
    V,Sy,By=map(mfrac,[VF,SF,BF]);m=Sy/V;q=By/V
    if entry['a']>1e-20 and entry['c']>1e-20:
        seed=M(str(entry['contacts'][0]))
        def obj(x):
            z=(m-x)/(1-q*x)
            w=V*(z-m)/(z-x)
            return w*fp(x,p)+(V-w)*fp(z,p)
        x=mp.findroot(lambda z:mp.diff(obj,z),(seed*M('.98'),seed*M('1.02')),tol=M('1e-90'),maxsteps=150)
        z=(m-x)/(1-q*x)
        assert 0<x<1/q<m<z
        mat=mp.matrix([[1,x,x*x],[0,1,2*x],[1,z,z*z]])
        rhs=mp.matrix([sign*x**p*mp.exp(-x*x),sign*polynomial(x,p,1)*mp.exp(-x*x),sign*z**p*mp.exp(-z*z)])
        a,b,c=mp.lu_solve(mat,rhs)
        assert abs(b+2*c*z-sign*polynomial(z,p,1)*mp.exp(-z*z))<M('1e-75')
        atoms=atomic_measure(VF,SF,BF,x=x)
        case='two finite support frequencies'
    elif p==1 and sign==1:
        y=V/By;e=mp.exp(-y*y)
        a=2*y**3*e;b=(1-2*y*y)*e;c=M(0)
        assert b>=0
        atoms=atomic_measure(VF,SF,BF,x=0,tail=True)
        case='inverse-moment tangent; supremum with high-frequency tail'
    elif p==1 and sign==-1:
        y=m;e=mp.exp(-y*y)
        a=M(0);c=2*y*e;b=-(1+2*y*y)*e
        atoms=atomic_measure(VF,SF,BF)
        case='single-frequency convex-minorant lower bound'
    elif p==2 and entry['c']>1e-20:
        y=m;e=mp.exp(-y*y)
        a=M(0);b=2*y**3*e;c=(1-2*y*y)*e
        assert c>=0
        atoms=atomic_measure(VF,SF,BF)
        case='first-moment tangent upper bound'
    else:
        a=c=M(0);b=1/mp.sqrt(2*mp.e)
        atoms=atomic_measure(VF,SF,BF,x=0,tail=True,constant=True)
        case='maximum-kernel upper bound; high-frequency tail'
    bound,cert=verified_dual(a,b,c,p,sign,sig)
    primal=check_primal(atoms,VF,SF,BF,p,sig)
    bound_string=outward_text(bound,up=sign==1)
    gap=upper(IV.mpf(bound_string)-primal) if sign==1 else upper(primal-IV.mpf(bound_string))
    assert gap>=0 and gap<M('1e-30'),gap
    return {'sigma':str(entry['sigma']),'component':'P' if p==1 else 'E','side':entry['side'],'VerifiedBound':bound_string,'PrimalObjectiveInterval':[outward_text(lower(primal)),outward_text(upper(primal),True)],'DualityGapUpper':outward_text(gap,True),'Case':case,'DualCertificate':cert,'AtomsScaledY':[{'y':txt(mfrac(x)),'weight':txt(mfrac(w))} for x,w in atoms],'PrimalAtomsRational':[{'y':str(x),'weight':str(w)} for x,w in atoms],'MomentCorner':'V_upper' if VF==VU else 'V_lower','InputBoxRationalOutward':True}

def main():
    explore=json.loads((R/'exploration.json').read_text())
    results=[]
    for entry in explore:
        ans=solve(entry);results.append(ans)
        print(json.dumps({k:ans[k] for k in ['sigma','component','side','VerifiedBound','DualityGapUpper']}),flush=True)
        box={'V_lower':str(VL),'V_upper':str(VU),'S_upper':str(SU),'B_upper':str(BU)}
        (R/'verified-results.json').write_text(json.dumps({'Results':results,'ArithmeticDigits':110,'IntervalArithmeticDigits':100,'ExactRationalOuterMomentBox':box,'Scope':'Positive spectral measures with the published outer moment box; not the full BFSS optimization','AllContinuousDualCertificatesPassed':all(z['DualCertificate']['ContinuousHalfAxisPassed'] for z in results)},indent=2),encoding='utf-8')

if __name__=='__main__':main()
