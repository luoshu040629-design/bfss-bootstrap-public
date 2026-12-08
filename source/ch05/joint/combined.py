"""Four-moment Gaussian response optimization and whole-frequency certificates."""
from pathlib import Path
from fractions import Fraction as F
import json,sys,importlib.util
import mpmath as mp
import sympy as sp

R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/joint'
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
v=module('inverse2',Path(__file__).resolve().parents[1]/'inverse_square/verify.py')
old=module('three',Path(__file__).resolve().parents[1]/'three_moment/optimize_and_verify.py')
mp.mp.dps=125;mp.iv.dps=115
M=mp.mpf;IV=mp.iv
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
for k in ['VL','VU','BU','SU']:setattr(old,k,getattr(v,k))
y=sp.symbols('y');POLY={};TURNS={}
for p in [1,2]:
    pol=y**(p+1);POLY[p]=[]
    for k in range(5):
        POLY[p].append(sp.lambdify(y,pol,'mpmath'))
        if k<4:pol=sp.expand(sp.diff(pol,y)-2*y*pol)
    TURNS[p]=[(F(a),F(b)) for (a,b),m in sp.Poly(pol,y).intervals(eps=sp.Rational(1,10**95)) if a>0]

def cert(coeff,p,sg,sig):
    al,a,b,c=[M(v.txt(t)) for t in coeff]
    assert al>=0 and c>=0
    assert c>0 or b>0 or (b==0 and a>=0)
    def hh(z,k):
        poly=al+a*z+b*z*z+c*z**3 if k==0 else a+2*b*z+3*c*z*z if k==1 else 2*b+6*c*z if k==2 else 6*c
        return poly-sg*POLY[p][k](z)*mp.exp(-z*z)
    def ih(z,k,alpha=al):
        poly=v.iv(alpha)+v.iv(a)*z+v.iv(b)*z*z+v.iv(c)*z**3 if k==0 else v.iv(a)+2*v.iv(b)*z+3*v.iv(c)*z*z if k==1 else 2*v.iv(b)+6*v.iv(c)*z if k==2 else 6*v.iv(c)
        return poly-sg*POLY[p][k](z)*IV.exp(-z*z)
    chain=[(v.mf(l),v.mf(h)) for l,h in TURNS[p]];saved={}
    tails={3:1 if c>0 else sg,2:1 if c>0 else v.sign(b) if b else -sg,
           1:1 if c>0 else v.sign(b) if b else v.sign(a) if a else sg}
    for k in [3,2,1]:
        for l,h in chain:
            q=ih(v.iv(l,h),k);assert v.lo(q)>0 or v.hi(q)<0,(k,q)
        roots=v.isolate(lambda z:hh(z,k),chain,tails[k])
        for l,h in roots:
            ql,qh=ih(v.iv(l),k),ih(v.iv(h),k)
            assert v.hi(ql)<0<v.lo(qh) or v.hi(qh)<0<v.lo(ql)
            assert all(h<aa or l>bb for aa,bb in chain)
        saved[k]=roots;chain=roots
    minval=min([al]+[v.lo(ih(v.iv(l,h),0)) for l,h in chain])
    padding=max(M(0),-minval)+M('1e-44');alpha=M(v.txt(al+padding))
    assert all(v.lo(ih(v.iv(l,h),0,alpha))>0 for l,h in chain)
    sf=F(str(sig));VF=v.VU if b>=0 else v.VL;BF=v.BU if a>=0 else v.BL
    cost=v.iv(alpha)*v.ivf(v.TU/sf**2)+v.iv(a)*v.ivf(BF/sf)+v.iv(b)*v.ivf(VF)+v.iv(c)*v.ivf(sf*v.SU)
    if p==2:cost/=v.ivf(sf)
    bound=v.hi(cost) if sg==1 else -v.hi(cost)
    return v.decimal_out(bound,up=sg==1),{'alpha':v.txt(alpha),'a':v.txt(a),'b':v.txt(b),'c':v.txt(c),'p':p,'TargetSign':sg,
       'FourthDerivativeRootsRational':[[str(l),str(h)] for l,h in TURNS[p]],
       'DerivativeRootBrackets':{str(k):[[v.txt(l),v.txt(h)] for l,h in rr] for k,rr in saved.items()},
       'MinimumHIntervalLower':v.txt(min([alpha]+[v.lo(ih(v.iv(l,h),0,alpha)) for l,h in chain])),
       'PositiveHalfAxisPassed':True,'Padding':v.txt(alpha-al)}

def two_from_VBS(V,S,B,x):
    m=S/V;q=B/V;z=(m-x)/(1-q*x);w=V*(z-m)/(z-x)
    return [(x,w),(z,V-w)]

def check_primal(atoms,sig,p):
    sf=F(str(sig));assert all(z>0 and w>0 for z,w in atoms)
    mm={k:sum(w*z**k for z,w in atoms) for k in [-2,-1,0,1]}
    assert v.VL<=mm[0]<=v.VU
    assert v.BL<=sf*mm[-1]<=v.BU
    assert sf**2*mm[-2]<=v.TU
    assert v.SL<=mm[1]/sf<=v.SU
    obj=IV.mpf(0)
    for z,w in atoms:
        zi=v.ivf(z);obj+=v.ivf(w)*zi**(p-1)*IV.exp(-zi*zi)
    if p==2:obj/=v.ivf(sf)
    return obj

def solve(entry):
    sig=M(str(entry['sigma']));sf=F(str(entry['sigma']));p=entry['p'];sg=1 if entry['side']=='upper' else -1;r=p+1
    if entry['side']=='lower' and sig>=M('.4'):
        V=v.mf(v.VU);harm=sig*V/v.mf(v.BL)
        seed=harm**3*mp.exp(-harm**2) if p==1 else mp.sqrt(harm**2*(2*harm**2-1)*mp.exp(-harm**2)/3)
        z=v.solve({'sigma':str(entry['sigma']),'p':p,'contacts':[str(seed)]})
        return {'sigma':str(entry['sigma']),'component':z['component'],'side':'lower','VerifiedBound':z['VerifiedLowerBound'],
                'DualCertificate':{**z['DualCertificate'],'PositiveHalfAxisPassed':True},
                'PrimalAtomsRational':z['PrimalAtomsRational'],'PrimalObjectiveInterval':z['PrimalObjectiveInterval'],
                'DualityGapUpper':z['DualityGapUpper'],'Case':'inverse-square active; first moment in a high-frequency tail'}
    if entry['alpha']<1e-15:
        z=old.solve(entry);dc=z['DualCertificate'];coeff=[M(0),M(dc['a']),M(dc['b']),M(dc['c'])]
        atoms=[(F(at['y']),F(at['weight'])) for at in z['PrimalAtomsRational']]
        case='inverse-square inactive'
    else:
        VF=v.VU if entry['b']>=0 else v.VL;BF=v.BU if entry['a']>=0 else v.BL
        V=v.mf(VF);B=v.mf(BF/sf);T=v.mf(v.TU/sf**2);S=v.mf(sf*v.SU)
        q=B/V;t=T/V;m=S/V
        if entry['c']>1e-12:
            prod=(t-q*q)/(m*q-1);summ=q+m*prod;disc=mp.sqrt(summ*summ-4*prod)
            x=2/(summ+disc);z=2/(summ-disc)
            mat=mp.matrix([[1,x,x*x,x**3],[0,1,2*x,3*x*x],[1,z,z*z,z**3],[0,1,2*z,3*z*z]])
            rhs=mp.matrix([sg*x**r*mp.exp(-x*x),sg*POLY[p][1](x)*mp.exp(-x*x),sg*z**r*mp.exp(-z*z),sg*POLY[p][1](z)*mp.exp(-z*z)])
            coeff=list(mp.lu_solve(mat,rhs));assert coeff[0]>0 and coeff[3]>0
            assert (coeff[1]>=0)==(entry['a']>=0) and (coeff[2]>=0)==(entry['b']>=0)
            for delta in [M('1e-76'),M('-1e-76')]:
                atoms=two_from_VBS(VF,sf*v.SU,BF/sf,F(v.txt(x+delta)))
                if sum(w/yy**2 for yy,w in atoms)<=v.TU/sf**2:break
            case='four active moment endpoints; two finite frequencies'
        else:
            variance=t-q*q
            def zof(xx):return 1/(q-variance/(1/xx-q))
            def objective(xx):
                zz=zof(xx);w=V*(q-1/zz)/(1/xx-1/zz)
                return w*xx**(p-1)*mp.exp(-xx*xx)+(V-w)*zz**(p-1)*mp.exp(-zz*zz)
            seed=M(str(entry['contacts'][0]))
            x=mp.findroot(lambda x:mp.diff(objective,x),(seed*M('.995'),seed*M('1.005')),tol=M('1e-100'),maxsteps=150)
            z=zof(x)
            mat=mp.matrix([[1,x,x*x],[0,1,2*x],[1,z,z*z]])
            rhs=mp.matrix([sg*x**r*mp.exp(-x*x),sg*POLY[p][1](x)*mp.exp(-x*x),sg*z**r*mp.exp(-z*z)])
            al,a,b=mp.lu_solve(mat,rhs);coeff=[al,a,b,M(0)]
            assert abs(a+2*b*z-sg*POLY[p][1](z)*mp.exp(-z*z))<M('1e-90')
            assert al>0 and (a>=0)==(entry['a']>=0) and (b>=0)==(entry['b']>=0)
            # Rational three-atom extension closes all four moments exactly.
            qf=(BF/sf)/VF;tf=(v.TU/sf**2)/VF;mf=(sf*v.SU)/VF
            r1=1/F(v.txt(x));r3=F(1,10**48)
            r2=(qf*(r1+r3)-r1*r3-tf)/(r1+r3-qf-r1*r3*mf)
            rr=[r1,r2,r3];atoms=[]
            for i,ri in enumerate(rr):
                rj,rk=[rr[j] for j in range(3) if j!=i]
                wi=VF*(tf-qf*(rj+rk)+rj*rk)/((ri-rj)*(ri-rk));atoms.append((1/ri,wi))
            case='inverse-square active; first moment in a high-frequency tail'
    bound,dc=cert(coeff,p,sg,sig)
    obj=check_primal(atoms,sig,p)
    gap=v.hi(IV.mpf(bound)-obj) if sg==1 else v.hi(obj-IV.mpf(bound))
    assert 0<gap<M('1e-30'),gap
    return {'sigma':str(entry['sigma']),'component':'P' if p==1 else 'E','side':entry['side'],'VerifiedBound':bound,
            'DualCertificate':dc,'PrimalAtomsRational':[{'ScaledFrequency':str(yy),'Weight':str(w)} for yy,w in atoms],
            'PrimalObjectiveInterval':[v.decimal_out(v.lo(obj)),v.decimal_out(v.hi(obj),True)],'DualityGapUpper':v.decimal_out(gap,True),'Case':case}

def main():
    rows=[]
    for entry in json.loads((R/'exploration.json').read_text()):
        row=solve(entry);rows.append(row)
        print(json.dumps({k:row[k] for k in ['sigma','component','side','VerifiedBound','DualityGapUpper']}),flush=True)
        out={'Results':rows,'ExactRationalOuterMomentBox':{k:str(t) for k,t in v.BOX.items()},'AllContinuousCertificatesPassed':True,
             'MaximumGap':v.txt(max(M(z['DualityGapUpper']) for z in rows)),'ArithmeticDigits':125,'IntervalDigits':115}
        (R/'verified-results.json').write_text(json.dumps(out,indent=2))

if __name__=='__main__':main()
