"""Independent replay of serialized rational primal and continuous dual certificates."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
import sympy as sp
import mpmath as mp
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
mp.mp.dps=135;mp.iv.dps=120
M=mp.mpf;IV=mp.iv
R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/inverse_square'
data=json.loads((R/'verified-results.json').read_text())
box={k:F(v) for k,v in data['ExactRationalOuterMomentBox'].items()}
def ivq(q):return IV.mpf(q.numerator)/q.denominator
def lower(v):return mp.make_mpf(v._mpi_[0])
def upper(v):return mp.make_mpf(v._mpi_[1])
def si(v):
    assert lower(v)>0 or upper(v)<0
    return 1 if lower(v)>0 else -1
def inside(a,b):return IV.mpf([str(a),str(b)])
def variation(signs):return sum(a!=b for a,b in zip(signs,signs[1:]))
def evaluate(expr,v):
    if expr==y:return v
    if expr.is_Rational:return ivq(F(expr))
    if expr.func==sp.Add:return sum((evaluate(z,v) for z in expr.args),IV.mpf(0))
    if expr.func==sp.Mul:
        value=IV.mpf(1)
        for z in expr.args:value*=evaluate(z,v)
        return value
    if expr.func==sp.Pow and expr.args[1].is_Integer:return evaluate(expr.args[0],v)**int(expr.args[1])
    if expr.func==sp.exp:return IV.exp(evaluate(expr.args[0],v))
    raise ValueError(expr)
records=[];y=sp.symbols('y')
for row in data['Results']:
    cert=row['DualCertificate'];p=cert['p'];r=p+1
    sig=F(row['sigma']);alpha,a,b=[F(cert[k]) for k in ['alpha','a','b']]
    assert alpha>0 and b>0 and a<0 and cert['c']=='0'
    h=sp.Rational(alpha.numerator,alpha.denominator)+sp.Rational(a.numerator,a.denominator)*y+sp.Rational(b.numerator,b.denominator)*y*y+y**r*sp.exp(-y*y)
    expressions=[sp.diff(h,y,k) for k in range(3)]
    fs=[lambda v,e=e:evaluate(e,v) for e in expressions]
    third=sp.Poly(sp.expand(sp.diff(y**r*sp.exp(-y*y),y,3)/sp.exp(-y*y)),y)
    turns=[tuple(F(v) for v in pair) for pair in cert['ThirdDerivativeCriticalRootBracketsRational']]
    # SymPy counts the endpoint y=0, whereas the Rolle partition uses y>0.
    assert third.count_roots(0,sp.oo)-(1 if third.eval(0)==0 else 0)==len(turns)
    assert all(third.count_roots(sp.Rational(l.numerator,l.denominator),sp.Rational(h.numerator,h.denominator))==1 for l,h in turns)
    second=[tuple(map(M,pair)) for pair in cert['SecondDerivativeRoots']]
    first=[tuple(map(M,pair)) for pair in cert['StationaryRoots']]
    second_signs=[si(fs[2](IV.mpf(0)))]+[si(fs[2](ivq(l) if l==h else IV.mpf([str(M(l.numerator)/l.denominator),str(M(h.numerator)/h.denominator)]))) for l,h in turns]+[1]
    assert variation(second_signs)==len(second)
    for l,h in second:
        assert si(fs[2](inside(l,l)))!=si(fs[2](inside(h,h)))
    first_signs=[si(fs[1](IV.mpf(0)))]+[si(fs[1](inside(l,h))) for l,h in second]+[1]
    assert variation(first_signs)==len(first)
    vals=[]
    for l,h in first:
        assert si(fs[1](inside(l,l)))!=si(fs[1](inside(h,h)))
        v=fs[0](inside(l,h));assert lower(v)>0;vals.append(lower(v))
    cost=ivq(alpha)*ivq(box['T_upper']/sig**2)+ivq(a)*ivq(box['B_lower']/sig)+ivq(b)*ivq(box['V_upper'])
    if p==2:cost/=ivq(sig)
    stated=F(row['VerifiedLowerBound'])
    assert upper(ivq(stated)+cost)<=0
    atoms=[(F(at['ScaledFrequency']),F(at['Weight'])) for at in row['PrimalAtomsRational']]
    assert all(z>0 and w>0 for z,w in atoms)
    moments={k:sum(w*z**k for z,w in atoms) for k in [-2,-1,0,1]}
    assert box['V_lower']<=moments[0]<=box['V_upper']
    assert box['B_lower']<=sig*moments[-1]<=box['B_upper']
    assert sig**2*moments[-2]<=box['T_upper']
    assert box['S_lower']<=moments[1]/sig<=box['S_upper']
    obj=IV.mpf(0)
    for z,w in atoms:
        zi=ivq(z);obj+=ivq(w)*zi**(p-1)*IV.exp(-zi*zi)
    if p==2:obj/=ivq(sig)
    gap=upper(obj-ivq(stated));assert 0<gap<M('1e-35')
    records.append({'sigma':row['sigma'],'component':row['component'],'AllFrequencyDualPassed':True,'ExactPrimalMomentBoxPassed':True,'GapUpper':mp.nstr(gap,100)})
out={'Results':records,'AllPassed':True,'MaximumGapUpper':mp.nstr(max(M(z['GapUpper']) for z in records),100),'IntervalDigits':120}
(R/'independent-replay.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
