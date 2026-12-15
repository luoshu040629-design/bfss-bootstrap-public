"""Full-channel native regression before releasing modular left projections."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def native_smoke():
 from fractions import Fraction as F
 from types import SimpleNamespace
 R=Path(os.environ['WARD_DATA_ROOT']);sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_crt_projection import MatrixPlan,split_primes
 from high_ward_modular_left import FourSplitField
 from finite_field import sqrt_mod
 def qmul(a,b):
  out=[F(0)]*4
  for u,x in enumerate(a):
   for v,y in enumerate(b):
    ip=u//2+v//2;rp=u%2+v%2;out[2*(ip%2)+rp%2]+=x*y*((-1)**(ip//2)*2**(rp//2))
  return tuple(out)
 Q=SimpleNamespace(ZERO=(F(0),)*4,ONE=(F(1),F(0),F(0),F(0)),parse=lambda q:tuple(map(F,q)),mul=qmul,
   scale=lambda q,s:tuple(x*s for x in q),add=lambda a,b:tuple(x+y for x,y in zip(a,b)),neg=lambda q:tuple(-x for x in q))
 p=next(split_primes());field=FourSplitField(p,sqrt_mod(2,p),sqrt_mod(-1,p))
 matrix=[[Q.parse(['2','1','1','0']),Q.ONE],[Q.parse(['1','0','0','1']),Q.parse(['3','-1','0','1'])]]
 solution=[Q.parse(['1/3','2/5','3/7','4/11']),Q.parse(['-2','1','-1/2','1/13'])];rhs=[]
 for row in matrix:
  value=Q.ZERO
  for a,b in zip(row,solution):value=Q.add(value,Q.mul(a,b))
  rhs.append(value)
 plan=MatrixPlan(matrix,Q);actual=plan.solve([[field.parse(q) for q in rhs]],field)
 assert actual==[[field.coefficients(field.parse(q)) for q in solution]] and plan.exact_replay([rhs],[solution])
 (S/'native-modular-smoke.json').write_text(json.dumps(dict(Passed=True,Prime=p,FourEmbeddingsCompared=True,NativeInverseAndExactReplayPassed=True)))
def main():
 from high_ward_singlet_boundary_project import main as run,modular_sources
 cfg=read(HERE/'boundary-projection-task.json');assert cfg['KernelTag']=='9c005ba24d8589c3f680' and cfg['ModularBackendValidation'] and cfg['DeferIncrementalRank']
 start=time.monotonic();native_smoke();run();result=read(S/'result.json');proof=read(S/'modular-left-projection-proof.json')
 assert result['Passed'] and result['LeftProjectionBackend']=='four-split-modular-CRT' and proof['AllCharacteristicZeroEquationsReplayed']
 reference=H/'general-singlet-boundary-project-v3-complete/raw-real-ward-rows.json';old=read(reference);new=read(S/'raw-real-ward-rows.json')
 assert old['Passed'] and new['Passed'] and old['Rows']==new['Rows'],'The full modular channel differs from the frozen exact Ward equations'
 result.update(FullFrozenChannelRowsExactlyEqual=True,RealRowsCompared=len(old['Rows']),FrozenRawRowsSHA256=sha(reference),
  SourceSHA256=modular_sources(),AllFourEmbeddingsComparedAndReconstructed=True,ExactOriginalProjectionEquationsReplayed=True,
  ProductionGatePassed=True,PhysicalDomainAssumptionsUnchanged=True,NoNewPhysicalEqualityClaim=True,Seconds=time.monotonic()-start)
 (S/'result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
