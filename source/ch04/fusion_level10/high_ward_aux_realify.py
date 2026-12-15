"""Construct an exact real auxiliary chart from physical-adjoint probes."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def main():
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_q4_linear import faithful,solve_columns,rows_from_columns,hermitian_columns
 from flint import fmpq_mat,nmod_mat,ctx
 try:ctx.threads=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
 except (AttributeError,TypeError):pass
 kernel=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True));Q=kernel.legacy.S.Q
 path=H/'auxiliary-minor-v2-complete/auxiliary-minor.json';basis=read(path);n=basis['Dimension'];assert n==131
 probes={};fingerprints=set();checks=0;inputs=[]
 for i in range(1,9):
  root=H/('general-aux-adjoint-s'+str(i).zfill(2)+'-v1-complete');result=read(root/'result.json')
  assert result['Passed'] and result['BasisSHA256']==sha(path);fingerprints.add(result['InputFingerprint'])
  for receipt in result['Completed']:
   f=root/('probe-'+str(receipt['Index']).zfill(3)+'.json');d=read(f)
   assert d['Passed'] and d['Index'] not in probes;probes[d['Index']]=d;checks+=d['IndependentAdjointChecks']
   inputs.append(dict(Path=str(f),SHA256=sha(f)))
 assert len(fingerprints)==1 and set(probes)==set(range(len(probes))) and len(probes)>=n+4
 matrix=[[Q.parse(q) for q in r['Coefficients']] for r in basis['CoefficientRows']]
 adjoint=[[Q.parse(q) for q in probes[i]['Adjoint']] for i in range(n)]
 assert all(probes[i]['Monomial']==basis['CoefficientRows'][i]['Monomial'] for i in range(n))
 progress('exact-complete-auxiliary-adjoint-coordinate-solve',Dimension=n)
 columns,proof=solve_columns(matrix,rows_from_columns(adjoint),Q)
 C=rows_from_columns(columns);identity=[[Q.ONE if i==j else Q.ZERO for j in range(n)] for i in range(n)]
 progress('physical-adjoint-involution-and-independent-holdouts',Dimension=n)
 conjugate_C=[[Q.conj(q) for q in row] for row in C]
 assert faithful(C)*faithful(conjugate_C)==faithful(identity),'Physical adjoint must square to identity'
 extras=[probes[i] for i in range(n,len(probes))]
 mextra=[[Q.parse(q) for q in r['Original']] for r in extras];nextra=[[Q.parse(q) for q in r['Adjoint']] for r in extras]
 assert faithful(mextra)*faithful(C)==faithful(nextra),'Independent auxiliary adjoint coefficient probes'
 hermitian,descriptions=hermitian_columns(columns,Q);all_hermitian=rows_from_columns(hermitian)
 assert faithful(C)*faithful([[Q.conj(q) for q in row] for row in all_hermitian])==faithful(all_hermitian)
 prime=basis['Prime'];r2=basis['SquareRoot2'];ip=basis['ImaginaryRoot']
 def embed(q):
  total=0
  for a,factor in zip(q,[1,r2,ip,r2*ip]):
   assert a.denominator%prime;total+=a.numerator*pow(a.denominator,prime-2,prime)*factor
  return total%prime
 progress('selecting-exact-Hermitian-auxiliary-basis',Columns=len(hermitian))
 finite=nmod_mat([[embed(q) for q in row] for row in all_hermitian],prime)
 rr,rank=finite.rref();assert rank==n
 selected=[next(j for j in range(2*n) if rr[i,j]) for i in range(n)]
 determinant=int(nmod_mat([[embed(hermitian[j][i]) for j in selected] for i in range(n)],prime).det());assert determinant
 chosen=[hermitian[j] for j in selected];square=rows_from_columns(chosen)
 inverse,inverse_proof=solve_columns(square,rows_from_columns(identity),Q)
 assert faithful(square)*faithful(rows_from_columns(inverse))==faithful(identity)
 save('auxiliary-real-basis.json',dict(Passed=True,ComplexBasisSHA256=sha(path),AdjointColumns=[[Q.serial(q) for q in col] for col in columns],
    HermitianBasisColumnsInComplexBasis=[[Q.serial(q) for q in col] for col in chosen],
    ComplexBasisColumnsInHermitianBasis=[[Q.serial(q) for q in col] for col in inverse],
    SelectedHermitianCombinations=[descriptions[j] for j in selected],RealAuxiliaryDimension=n,
    ExactSolve=proof,ExactInverse=inverse_proof,Inputs=inputs,InputFingerprint=next(iter(fingerprints)),
    FinitePrime=prime,NonzeroHermitianBasisMinor=determinant,PhysicalAdjointInvolutionReplayed=True,
    IndependentCoefficientProbes=len(extras)*n,OriginalAdmittedAuxiliaryCouplingEmbeddingPending=True,
    NoAuxiliaryMomentSetToZero=True,NoPhysicalGramRowAdded=True))
 save('result.json',dict(Passed=True,ComplexAuxiliaryDimension=n,RealAuxiliaryDimension=n,
    PhysicalAdjointAndCoefficientConjugationChecks=checks,IndependentAdditionalCoefficientChecks=len(extras)*n,
    AllExactMatrixEquationsReplayed=True,PhysicalAdjointInvolutionReplayed=True,
    BasisSHA256=sha(S/'auxiliary-real-basis.json'),CompleteAuxiliaryRealChartReady=True,
    OldAdmittedCouplingsMustBeEmbeddedBeforeJointElimination=True,JointWardEliminationPending=True,
    BoundaryLeftInvariantCoordinateProjectionPending=True,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
