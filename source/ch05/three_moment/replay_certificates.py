"""Independently replay serialized coefficients and exact rational measures."""
from pathlib import Path
from fractions import Fraction as F
import json
import sympy as sp
import mpmath as mp

R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/three_moment'
data=json.loads((R/'verified-results.json').read_text())
mp.mp.dps=120;iv=mp.iv;iv.dps=110
low=lambda x:mp.make_mpf(x._mpi_[0])
high=lambda x:mp.make_mpf(x._mpi_[1])
def iq(x):
    x=F(x);return iv.mpf(x.numerator)/x.denominator
def interval(z):return iv.mpf(z)
def sign(x):
    if low(x)>0:return 1
    if high(x)<0:return -1
    assert low(x)==high(x)==0, x
    return 0
y=sp.symbols('y',positive=True)
polys={}
for p in (1,2):
    polys[p]=[]
    for k in range(4):
        poly=sp.Poly(sp.simplify(sp.diff(y**p*sp.exp(-y*y),y,k)/sp.exp(-y*y)),y)
        polys[p].append([(int(power[0]),int(coef)) for power,coef in poly.terms()])
    third=sp.Poly(sum(coef*y**power for power,coef in polys[p][3]),y)
    if p==2:third=sp.div(third,sp.Poly(y,y))[0]
    assert third.count_roots(0,sp.oo)==2
def polyval(x,p,k):return sum(coef*x**power for power,coef in polys[p][k])

box={k:F(v) for k,v in data['ExactRationalOuterMomentBox'].items()}
rows=[]
for row in data['Results']:
    cc=row['DualCertificate'];a,b,c=[iv.mpf(cc[k]) for k in ('a','b','c')];p=cc['p'];sg=cc['target_sign']
    def H(x,k):
        polynomial=a+b*x+c*x*x if k==0 else b+2*c*x if k==1 else 2*c
        return polynomial-sg*polyval(x,p,k)*iv.exp(-x*x)
    assert sign(a)>=0 and sign(c)>=0 and (sign(c)>0 or sign(b)>=0)
    if p==1:turn=[iv.sqrt((3-iv.sqrt(6))/2),iv.sqrt((3+iv.sqrt(6))/2)]
    else:turn=[iv.sqrt((9-iv.sqrt(33))/4),iv.sqrt((9+iv.sqrt(33))/4)]
    qsigns=[sign(H(iv.mpf(0),2))]+[sign(H(t,2)) for t in turn]+[1 if sign(c)>0 else -sg]
    qcount=sum(x*z<0 for x,z in zip(qsigns,qsigns[1:]))
    qr=cc['H_second_derivative_roots'];dr=cc['H_stationary_roots']
    assert len(qr)==qcount
    for l,r in qr:assert sign(H(iv.mpf(l),2))*sign(H(iv.mpf(r),2))==-1
    dsigns=[sign(H(iv.mpf(0),1))]+[sign(H(iv.mpf(z),1)) for z in qr]+[1 if sign(c)>0 else sign(b) if sign(b)!=0 else sg]
    dcount=sum(x*z<0 for x,z in zip(dsigns,dsigns[1:]))
    assert len(dr)==dcount
    for l,r in dr:
        assert sign(H(iv.mpf(l),1))*sign(H(iv.mpf(r),1))==-1
        assert low(H(iv.mpf([l,r]),0))>0
    assert all(mp.mpf(qr[i][1])<mp.mpf(qr[i+1][0]) for i in range(len(qr)-1))
    assert all(mp.mpf(dr[i][1])<mp.mpf(dr[i+1][0]) for i in range(len(dr)-1))
    sig=F(row['sigma']);V=box['V_upper'] if sign(b)>=0 else box['V_lower']
    cost=a*iq(box['B_upper']/sig)+b*iq(V)+c*iq(sig*box['S_upper'])
    if p==2:cost/=iq(sig)
    bound=iv.mpf(row['VerifiedBound'])
    assert low(bound-cost)>=0 if sg==1 else low(-cost-bound)>=0
    atoms=[(F(z['y']),F(z['weight'])) for z in row['PrimalAtomsRational']]
    assert all(x>0 and w>0 for x,w in atoms)
    assert sum(w for x,w in atoms)==V
    assert sum(x*w for x,w in atoms)==sig*box['S_upper']
    assert sum(w/x for x,w in atoms)<=box['B_upper']/sig
    primal=sum(iq(w)*iq(x)**(p-1)*iv.exp(-iq(x)**2) for x,w in atoms)
    if p==2:primal/=iq(sig)
    gap=high(bound-primal) if sg==1 else high(primal-bound)
    assert 0<=gap<mp.mpf('1e-30')
    rows.append({'sigma':row['sigma'],'component':row['component'],'side':row['side'],'ContinuousDualPassed':True,'ExactPrimalMomentsPassed':True,'GapUpper':mp.nstr(gap,20)})
report={'Passed':True,'Directions':len(rows),'MaximumGapUpper':mp.nstr(max(mp.mpf(z['GapUpper']) for z in rows),20),'IndependentSymbolicDerivativeConstruction':True,'SerializedCertificatesReplayed':True,'IntervalArithmeticDigits':110,'Rows':rows}
(R/'independent-replay.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in report.items() if k!='Rows'},indent=2))
