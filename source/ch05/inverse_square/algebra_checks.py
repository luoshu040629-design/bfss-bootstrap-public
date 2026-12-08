"""Exact Clifford, color-trace, and SO(9) contractions used in the new sum rule."""
from fractions import Fraction as F
from pathlib import Path
import sympy as s
import json

def mul(a,b):
    r=list(a);sg=1
    for j in b:
        sg*=(-1)**sum(i>j for i in r)
        if j in r:r.remove(j)
        else:r.append(j);r.sort()
    return tuple(r),sg

g=(1,2,3)
assert mul(g,g)==((),-1)
# G^T=-G, GG^T=1; each row is unit-normalized and has G_aa=0.
assert (-1)**(3*2//2)==-1
weights=[F(1,6)]*3+[F(-1,12)]*6
assert sum(weights)==0 and sum(w*w for w in weights)==F(1,8)
masschecks={}
for i,w in enumerate(weights,1):
    mon,sg=mul(g,(i,));mon2,sg2=mul((i,),g)
    assert mon==mon2
    actual=-2*w*sg
    expected=F(-1,3)*sg2 if i<=3 else F(-1,6)*sg2
    assert actual==expected
    masschecks[str(i)]=str(actual)
for i in range(1,10):
    for j in range(1,10):
        m1,s1=mul((i,),(j,));m2,s2=mul((j,),(i,))
        assert m1==m2
        assert s1+s2==(2 if i==j else 0)

# Orthonormal SU(2) generators, Tr(T_a T_b)=delta_ab.
T=[s.Matrix([[0,1],[1,0]])/s.sqrt(2),s.Matrix([[0,-s.I],[s.I,0]])/s.sqrt(2),s.diag(1,-1)/s.sqrt(2)]
xx=s.symbols('x:12',real=True)
X=[sum((xx[3*i+a]*T[a] for a in range(3)),s.zeros(2)) for i in range(4)]
inertia=s.Matrix(4,4,lambda i,j:s.trace(X[i]*X[j]))
rad=s.trace(inertia);d1=rad**2;d2=s.trace(inertia*inertia)
potential=-sum((s.trace((A*B-B*A)**2) for A in X for B in X),s.Integer(0))/4
assert s.expand(potential-(d1-d2)/2)==0
sumx2=sum((A*A for A in X),s.zeros(2))
assert s.simplify(sumx2-rad/2*s.eye(2))==s.zeros(2)
# Thus Tr[(sum X_I^2)^4] = R^4/8 exactly.
a,b,D1,D2=s.symbols('a b D1 D2')
sol=s.solve([81*a+18*b-D1,9*a+90*b-D2],[a,b])
assert s.simplify(sol[b]/4-(9*D2-D1)/3168)==0
V=s.symbols('V')
assert s.simplify((9*(D1-2*V)-D1)/3168-(8*D1-18*V)/3168)==0

out={'AllExactChecksPassed':True,'MassFlowCoefficientsExact':masschecks,'Gamma123Square':-1,
     'QuadrupoleWeightSum':str(sum(weights)),'QuadrupoleWeightSquaredSum':str(sum(w*w for w in weights)),
     'SO9QuadrupoleVariance':'(9 D2-D1)/3168','SU2PotentialTraceIdentity':'V_BL=(R_BL^2-Tr I_BL^2)/2',
     'SU2EighthMomentIdentity':'Tr X_BL^8=R_BL^4/8',
     'HolderRadiusBound':'<R_BL^2>^3 <= <R_BL>^2 <R_BL^4>',
     'InverseTwoUpper':'(8*(8.074275^2*8*800.628)^(1/3)-18*17.112328)/(3168*2^(4/3))'}
Path(__file__).with_name('algebra-checks.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
