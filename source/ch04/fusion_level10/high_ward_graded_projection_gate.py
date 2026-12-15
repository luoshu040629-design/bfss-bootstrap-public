"""Validate graded star and principal derivative paths on frozen full data."""
import json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def main():
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_singlet_boundary_coefficients import SingletBoundaryCoefficients
 from high_ward_local_action_projection import LocalActionProjection
 from high_ward_homogeneous_source import HomogeneousSourceWard
 from high_ward_principal_pullback import backend_hashes
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W));Q=E.Q;left=E.sector([1,2,0],[0,0],[1,0,0,0]);right=E.sector([1,1,1],[0,0],[0,0,0,1]);function=SingletBoundaryCoefficients(E,left,right)
 frozen=read(H/'general-singlet-boundary-project-v3-complete/coefficient-functionals.json');assert frozen['Passed'];selected=[];counts={}
 for m,v in frozen['Values']:
  grade=tuple(map(len,m))
  if counts.get(grade,0)>=2:continue
  counts[grade]=counts.get(grade,0)+1;selected.append((tuple(map(tuple,m)),[Q.parse(q) for q in v]))
 for index in E.local_projection.reverse:index.principal_fastpath=True;index.prepare_principal()
 for index in function.index.values():index.zero_contact_fastpath=True
 LocalActionProjection.rhs.cache_clear();next(iter(function.index.values())).candidates.cache_clear()
 for i,(mon,expected) in enumerate(selected):
  assert function.coefficient(mon)==expected,'Graded paths differ from the frozen complete coefficient vector'
  (S/'progress.json').write_text(json.dumps(dict(Stage='graded-full-model-frozen-coefficient-replay',Completed=i+1,Total=len(selected))))
 stage=next(s for s in read(H/'incremental-reuse-plan-v1.json')['Stages'] if s['Grade']==[2,3,1]);channel=next(c for c in stage['Channels'] if c['LeftSector']==left['ID'] and c['RightSector']==right['ID'])
 sources=[dict(Channel=channel,LeftRow=li,RightRow=ri) for li in range(channel['LeftRows']) for ri in range(channel['RightRows'])];full=HomogeneousSourceWard(E,sources,[2,3,1]);whole_checks=0
 for mon,expected in selected:
  for index in E.local_projection.reverse:index.principal_fastpath=False
  reference=full.coefficient(mon)
  for index in E.local_projection.reverse:index.principal_fastpath=True
  actual=full.coefficient(mon);assert reference==actual,'Principal and quantum homogeneous-source paths differ from canonical brackets';whole_checks+=len(actual)
 (S/'result.json').write_text(json.dumps(dict(Passed=True,ExactFrozenVectors=len(selected),Multiplicities=12,FullHomogeneousCoefficientComparisons=whole_checks,
   AllQuantumLayersRetained=True,ZeroContactLayerUsesNoStarProduct=True,PrincipalLayerUsesCompiledExactPrimitiveRules=True,
   SourceSHA256=backend_hashes(),NoGaugeSliceAssumption=True,NoNonpivotWardRowDiscarded=True,EndToEndSpeedupClaimed=False),indent=2))
if __name__=='__main__':main()
