from pathlib import Path
import json
import math
import mpmath as mp
import numpy as np
from scipy.optimize import differential_evolution

R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/generalN'
R.mkdir(parents=True,exist_ok=True)
mp.mp.dps=90
M=mp.mpf
xlo=M('8.074159')/(18*mp.power(2,M(2)/3))
xhi=M('8.074275')/(18*mp.power(2,M(2)/3))
klo=M('17.112328')/(36*mp.root(2,3))
khi=M('17.112636')/(36*mp.root(2,3))
vlo=M('9.9790178')/56+M(1)/32
vhi=M('9.9791790')/56+M(1)/32
slo=M(9)/4*klo
shi=M(9)/4*khi
B=xhi/4
zstar=mp.sqrt(mp.findroot(lambda u:mp.exp(u)-1-2*u,(1,1.5)))
cstar=(1-mp.exp(-zstar*zstar))/zstar

# Exact Clifford-monomial calculation, independent of a matrix representation.
def cmul(a,b):
    out=list(a);sign=1
    for j in b:
        sign*=(-1)**sum(i>j for i in out)
        if j in out:out.remove(j)
        else:out.append(j);out.sort()
    return tuple(out),sign
def poly_mul(a,b):
    out={}
    for ka,va in a.items():
        for kb,vb in b.items():
            key,sg=cmul(ka,kb);out[key]=out.get(key,0)+va*vb*sg
    return {k:v for k,v in out.items() if v}
def comm(a,b):
    q=poly_mul(a,b)
    for k,v in poly_mul(b,a).items():q[k]=q.get(k,0)-v
    return {k:v for k,v in q.items() if v}
g={(1,2,3):1}
assert poly_mul(g,g)=={():-1}
checks={}
for i in range(1,10):
    actual=comm(g,comm(g,{(i,):1}))
    expected={} if i<=3 else {(i,):-4}
    assert actual==expected
    checks[str(i)]=str(actual)

def P_lower(sig):
    z=sig*shi/vlo
    return vlo*(1-cstar*z if z<=zstar else mp.exp(-z*z))

def energy_cutoff(sig):
    # Every chosen interval is a valid lower bound, irrespective of whether the
    # search finds the global optimum. Evaluate the final pair at 90 digits.
    V,S,beta=float(vlo),float(shi),float(B)
    sf=float(sig)
    def loss(p):
        u=math.exp(p[0]);v=1+math.exp(p[1])
        a=V/beta*u;b=S/V/(1-u)*v
        logmass=math.log(V)+math.log1p(-u)+math.log1p(-1/v)
        return -(logmass+min(math.log(a)-(sf*a)**2,math.log(b)-(sf*b)**2))
    res=differential_evolution(loss,[(-200,-1e-6),(-16,4)],seed=20261204,popsize=22,maxiter=350,tol=1e-10,polish=True)
    u=mp.exp(M(repr(float(res.x[0]))));v=1+mp.exp(M(repr(float(res.x[1]))))
    a=vlo/B*u;b=shi/vlo/(1-u)*v
    mass=vlo-a*B-shi/b
    assert mass>0 and 0<a<b
    val=mass*min(a*mp.exp(-(sig*a)**2),b*mp.exp(-(sig*b)**2))
    return a,b,val

def text(v):return mp.nstr(v,60)
inputs={'x2':[text(xlo),text(xhi)],'K':[text(klo),text(khi)],'V':[text(vlo),text(vhi)],'s1':[text(slo),text(shi)],'sminus1':[text(vlo*vlo/shi),text(B)],'mean_frequency':[text(slo/vhi),text(shi/vlo)],'harmonic_frequency':[text(vlo/B),text(shi/vlo)],'general_variance_upper':text(M(3)/4*mp.sqrt(xhi*khi)),'zstar':text(zstar),'cstar':text(cstar)}
rows=[]
for sigma in ['0.1','0.2','0.5','1.0','2.0']:
    sig=M(sigma);a,b,elo=energy_cutoff(sig)
    row={'sigma':sigma,'P_lower':text(P_lower(sig)),'P_upper':text(min(vhi,B/(sig*mp.sqrt(2*mp.e)))),'E_lower':text(elo),'E_upper':text(min(shi,vhi/(sig*mp.sqrt(2*mp.e)),B/(mp.e*sig*sig))),'old_P_upper':text(vhi),'old_E_upper':text(vhi/(sig*mp.sqrt(2*mp.e))),'a':text(a),'b':text(b)}
    assert M(row['P_lower'])<=M(row['P_upper']) and M(row['E_lower'])<=M(row['E_upper'])
    rows.append(row)
result={'Inputs':inputs,'ResponseBounds':rows,'ArithmeticDigits':90,'CliffordChecks':checks,'EnergyLowerScope':'Valid evaluated cutoffs; global optimality not asserted','LiteratureSource':'https://arxiv.org/html/2611.14512v1#S2.T2','LiteratureTable':2,'x2Conversion':'TrX2_BL/(18*2^(2/3))','KConversion':'V_BL/(36*2^(1/3))','VConversion':'detM_BL/56+1/32'}
(R/'spectral-and-response-bounds.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'Inputs':inputs,'ResponseBounds':rows},indent=2))
