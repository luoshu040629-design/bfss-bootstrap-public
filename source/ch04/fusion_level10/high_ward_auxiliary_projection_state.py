"""Reuse the certified 131-dimensional Hermitian X psi^6 coordinate chart."""
import hashlib,json
from pathlib import Path
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def prepare(engine,H,offset=6654):
 from high_ward_q4_linear import faithful
 from high_ward_virtual_overlay import install
 Q=engine.Q;H=Path(H);path=H/'auxiliary-minor-v2-complete/auxiliary-minor.json';basis=read(path)
 assert basis['Passed'] and basis['Dimension']==131 and basis['CompleteComplexAuxiliarySpace']
 candidates=list(H.glob('*-complete/auxiliary-real-basis.json'));assert candidates
 paths=[p for p in candidates if read(p).get('ComplexBasisSHA256')==sha(path)];assert paths and len({sha(p) for p in paths})==1
 realpath=paths[0];real=read(realpath);assert real['Passed'] and real['RealAuxiliaryDimension']==131 and real['PhysicalAdjointInvolutionReplayed']
 if not any(name.startswith('rationalized-virtual-psi4-sectors/') for name in engine.sym.index):install(engine.sym)
 columns=[[Q.parse(q) for q in col] for col in real['HermitianBasisColumnsInComplexBasis']]
 transform=[list(row) for row in zip(*columns)];complex_matrix=[[Q.parse(q) for q in r['Coefficients']] for r in basis['CoefficientRows']]
 product=faithful(complex_matrix)*faithful(transform);n=131
 matrix=[[Q.parse([str(product[4*i+u,4*j]) for u in range(4)]) for j in range(n)] for i in range(n)]
 probes=[tuple(map(tuple,r['Monomial'])) for r in basis['CoefficientRows']];extras=[]
 for receipt in real['Inputs']:
  p=Path(receipt['Path']);assert sha(p)==receipt['SHA256'];d=read(p)
  if d['Index']>=n:extras.append(tuple(map(tuple,d['Monomial'])))
 assert len(extras)>=4
 return dict(Grade=[1,0,6],Kind='Hermitian-Xpsi6-auxiliary',Dimension=n,Matrix=matrix,Probes=probes,Extra=extras[:8],
   ComplexOperators=[(r['Block'],r['Left'],r['Right']) for r in basis['Operators']],RealTransform=transform,
   Chart=[[Q.ONE if i==j else Q.ZERO for j in range(n)] for i in range(n)],Offset=offset,
   Proof=dict(Grade=[1,0,6],MinorSHA256=sha(path),HermitianAuxiliaryBasisSHA256=sha(realpath),
    FullPolynomialIdentityByScalarInvarianceAndCharacterCompleteMinor=True,NoAuxiliaryMomentSetToZero=True))

def basis_coefficients(state,engine,mon):
 if state.get('Kind')!='Hermitian-Xpsi6-auxiliary':return [engine.oracle.leading_entry(*op,mon) for op in state['Operators']]
 Q=engine.Q;original=[engine.oracle.leading_entry(*op,mon) for op in state['ComplexOperators']];out=[]
 for j in range(state['Dimension']):
  value=Q.ZERO
  for a,row in zip(original,state['RealTransform']):
   if any(a) and any(row[j]):value=Q.add(value,Q.mul(a,row[j]))
  out.append(value)
 return out
