"""Simple exact analytic witness implied by the m=k=3 EEB lift."""
import json
import sympy as s
from dual_source import ROOT

def prove():
    A,B,C,Z1,Z2,Z3,T1,T2,beta=s.symbols('A B C Z1 Z2 Z3 T1 T2 beta')
    weights=[s.Rational(1,9),(16+s.sqrt(6))/36,(16-s.sqrt(6))/36]
    T3=(-beta*C/8-weights[0]*T1-weights[1]*T2)/weights[2]
    root_sum=B+A-2*Z1+2*(Z1+A-2*Z2)+4*(Z2+A-2*Z3)
    radau_sum=8*sum(w*(Z3-A-T) for w,T in zip(weights,[T1,T2,T3]))
    assert s.simplify(root_sum+radau_sum-(beta*C+B-A))==0
    assert all(w>0 for w in weights)
    # Entrywise linear identity, so it holds for Hermitian matrix variables.
    r=s.Rational(3707,9000);temp=s.Rational(1,2);a=s.Rational(257,100)
    K,F=s.symbols('K F');beta=1/temp
    M=s.Matrix([[9*beta/2,2*beta*K-9],[2*beta*K-9,72*beta*r]])
    v=s.Matrix([a,-1]);U=27*a/16+27*temp/4+27*r/a
    witness=s.Rational(3,8)/(a*beta)*(v.T*M*v)[0]+s.Rational(3,8)*(-2*F)
    assert s.simplify(U-(3*K/2+3*F/4)-witness)==0
    report=dict(passed=True,temperature='1/2',radius='3707/9000',upper_rational=str(U),upper_decimal=float(U),
        exact_lift_identity=True,exact_energy_witness=True,
        lift_identity='beta C + B - A = R1 + 2 R2 + 4 R3 + 8 sum_j w_j S_j',
        root_contraction='R_h = [I,-I] root_h [I;-I]',radau_contraction='S_j = top-left principal block of Radau_j',
        general_upper='E <= 27 T / 4 + 27 sqrt(x2) / 2',
        scope='Coarse analytic bound implied by the same finite EEB lift; superseded by the sharper certified numerical witness')
    (ROOT/'dual-bounds-20261019/analytic-bound.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))
    return report

if __name__=='__main__':prove()
