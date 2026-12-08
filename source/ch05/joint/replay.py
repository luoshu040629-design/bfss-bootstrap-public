"""Independent symbolic/interval replay of both sides of the four-moment bounds."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
import sympy as sp
import mpmath as mp
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
mp.mp.dps=135;mp.iv.dps=120
M=mp.mpf;IV=mp.iv;R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/joint';y=sp.symbols('y')
data=json.loads((R/'verified-results.json').read_text());box={k:F(z) for k,z in data['ExactRationalOuterMomentBox'].items()}
def iq(q):return IV.mpf(q.numerator)/q.denominator
def lo(z):return mp.make_mpf(z._mpi_[0])
def hi(z):return mp.make_mpf(z._mpi_[1])
def ev(e,z):
    if e==y:return z
    if e.is_Rational:return iq(F(e))
    if e.func==sp.Add:return sum((ev(a,z) for a in e.args),IV.mpf(0))
    if e.func==sp.Mul:
        value=IV.mpf(1)
        for a in e.args:value*=ev(a,z)
        return value
    if e.func==sp.Pow and e.args[1].is_Integer:return ev(e.args[0],z)**int(e.args[1])
    if e.func==sp.exp:return IV.exp(ev(e.args[0],z))
    raise ValueError(e)
def ivpair(pair):return IV.mpf([str(pair[0]),str(pair[1])])
def sgn(z):
    assert lo(z)>0 or hi(z)<0
    return 1 if lo(z)>0 else -1
def change(ss):return sum(a!=b for a,b in zip(ss,ss[1:]))
def right_sign_at_zero(expr):
    value=expr.subs(y,0)
    while value==0:
        expr=sp.diff(expr,y);value=expr.subs(y,0)
    return 1 if value>0 else -1
records=[]
for row in data['Results']:
    dc=row['DualCertificate'];p=dc['p'];sg=dc['TargetSign'] if 'TargetSign' in dc else dc['target_sign'];sf=F(row['sigma'])
    al,a,b,c=[F(dc[k]) for k in ['alpha','a','b','c']];assert al>=0 and c>=0
    h=sp.Rational(al.numerator,al.denominator)+sp.Rational(a.numerator,a.denominator)*y+sp.Rational(b.numerator,b.denominator)*y*y+sp.Rational(c.numerator,c.denominator)*y**3-sg*y**(p+1)*sp.exp(-y*y)
    expressions=[sp.diff(h,y,k) for k in range(4)]
    generic='FourthDerivativeRootsRational' in dc
    order=4 if generic else 3
    rootkey='FourthDerivativeRootsRational' if generic else 'ThirdDerivativeCriticalRootBracketsRational'
    turnpoly=sp.Poly(sp.expand(sp.diff(y**(p+1)*sp.exp(-y*y),y,order)/sp.exp(-y*y)),y)
    turns=[tuple(F(z) for z in pair) for pair in dc[rootkey]]
    assert turnpoly.count_roots(0,sp.oo)-(turnpoly.eval(0)==0)==len(turns)
    for l,r in turns:assert turnpoly.count_roots(sp.Rational(l.numerator,l.denominator),sp.Rational(r.numerator,r.denominator))==1
    critical=[IV.mpf([str(M(l.numerator)/l.denominator),str(M(r.numerator)/r.denominator)]) for l,r in turns]
    tails={3:1 if c>0 else sg,2:1 if c>0 else (1 if b>0 else -1) if b else -sg,1:1 if c>0 or b>0 else -1}
    for k in range(order-1,0,-1):
        roots=dc['DerivativeRootBrackets'][str(k)] if generic else dc['SecondDerivativeRoots' if k==2 else 'StationaryRoots']
        signs=[right_sign_at_zero(expressions[k])]+[sgn(ev(expressions[k],z)) for z in critical]+[tails[k]]
        assert change(signs)==len(roots)
        for l,r in roots:
            assert sgn(ev(expressions[k],IV.mpf(l)))!=sgn(ev(expressions[k],IV.mpf(r)))
        critical=[ivpair(pair) for pair in roots]
    assert all(lo(ev(h,z))>0 for z in critical)
    assert c>0 or b>0 or (b==0 and a>=0)
    VF=box['V_upper'] if b>=0 else box['V_lower'];BF=box['B_upper'] if a>=0 else box['B_lower']
    cost=iq(al)*iq(box['T_upper']/sf**2)+iq(a)*iq(BF/sf)+iq(b)*iq(VF)+iq(c)*iq(sf*box['S_upper'])
    if p==2:cost/=iq(sf)
    stated=F(row['VerifiedBound'])
    assert hi(cost-iq(stated))<=0 if sg==1 else hi(cost+iq(stated))<=0
    atoms=[(F(at['ScaledFrequency']),F(at['Weight'])) for at in row['PrimalAtomsRational']]
    assert all(z>0 and w>0 for z,w in atoms)
    mm={k:sum(w*z**k for z,w in atoms) for k in [-2,-1,0,1]}
    assert box['V_lower']<=mm[0]<=box['V_upper']
    assert box['B_lower']<=sf*mm[-1]<=box['B_upper']
    assert sf**2*mm[-2]<=box['T_upper']
    assert box['S_lower']<=mm[1]/sf<=box['S_upper']
    obj=IV.mpf(0)
    for z,w in atoms:
        zi=iq(z);obj+=iq(w)*zi**(p-1)*IV.exp(-zi*zi)
    if p==2:obj/=iq(sf)
    gap=hi(iq(stated)-obj) if sg==1 else hi(obj-iq(stated));assert 0<gap<M('1e-30')
    records.append({'sigma':row['sigma'],'component':row['component'],'side':row['side'],'Passed':True,'GapUpper':mp.nstr(gap,100)})
out={'Results':records,'AllPassed':True,'MaximumGapUpper':mp.nstr(max(M(z['GapUpper']) for z in records),100),'IntervalDigits':120}
(R/'independent-replay.json').write_text(json.dumps(out,indent=2));print('PASSED',len(records),'maximum gap',out['MaximumGapUpper'])
