"""Compare bucketed coefficients with frozen exact projections and old ordering."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def main():
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_singlet_boundary_coefficients import SingletBoundaryCoefficients
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W),cache_directory=S/'action-cache');Q=E.Q
 left=E.sector([1,2,0],[0,0],[1,0,0,0]);right=E.sector([1,1,1],[0,0],[0,0,0,1]);function=SingletBoundaryCoefficients(E,left,right)
 path=H/'general-singlet-boundary-project-v3-complete/coefficient-functionals.json';data=read(path);assert data['Passed']
 selected=[];counts={}
 for mon,value in data['Values']:
  grade=tuple(map(len,mon))
  if counts.get(grade,0)>=2:continue
  counts[grade]=counts.get(grade,0)+1;selected.append((tuple(map(tuple,mon)),[Q.parse(q) for q in value]))
 start=time.monotonic()
 for i,(mon,expected) in enumerate(selected):
  assert function.coefficient(mon)==expected,'Bucketed enumeration differs from frozen fully checked coefficients'
  (S/'progress.json').write_text(json.dumps(dict(Stage='bucketed-coefficients-exact-frozen-replay',Completed=i+1,Total=len(selected))))
 elapsed=time.monotonic()-start
 mon,expected=selected[0]
 t=time.monotonic();reference=function.coefficient_reference(mon);old_seconds=time.monotonic()-t
 t=time.monotonic();optimized=function.coefficient(mon);new_seconds=time.monotonic()-t
 assert reference==optimized==expected
 result=dict(Passed=True,ExactCoefficientVectors=len(selected),Multiplicities=12,OldAndNewOrderExactlyEqual=True,
   FrozenProjectionSHA256=hashlib.sha256(path.read_bytes()).hexdigest(),
   CandidateTupleVisitsPerProbeBefore=len(function.coupling),CandidateTupleVisitsPerProbeAfter=len(function.index),
   WarmSingleProbeOldSeconds=old_seconds,WarmSingleProbeNewSeconds=new_seconds,
   EndToEndClusterSpeedupClaimed=False,ExactReplaySeconds=elapsed)
 (S/'result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
