"""Gate general Gram transport against the established scalar pair and a vector pair."""
import json,os,sys,time
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()


def read(p):return json.loads(p.read_text())
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))


def scalar_reference(engine):
 Q=engine.Q;zero=[0,0,0,0];sp=[0,0,0,1]
 a=engine.sector([4,0,0],[0,0],zero);b=engine.sector([3,0,1],[0,0],sp)
 old=H/'gram-reuse-pilot-v3-complete';proof=read(old/'result.json');raw=read(old/'raw-real-ward-rows.json')
 assert proof['Passed'] and raw['Passed']
 lm=read(old/'left-row-actions.json');rm=read(old/'right-row-actions.json')
 assert lm['Passed'] and rm['Passed'] and rm['Completed']==rm['Expected']
 vertex=engine.vertices['spin',tuple(sp),tuple(sp),tuple(zero)]
 cg={(r,al):c for r,al,c in engine.sym.vertex_component(vertex,1,0)};beta=engine.hw('spin',sp)
 al,c=next((al,c) for (r,al),c in cg.items() if r==beta)
 sigma=Q.mul(c,engine.kernel.legacy.S.inv(cg[al,beta]))
 assert all(q==Q.mul(sigma,cg[al,r]) for (r,al),q in cg.items()),'Exact transpose phase'
 maps=dict(Left=[[Q.mul(c,Q.parse(q)) for q in row] for row in lm['Coefficients']],
  Right=[[Q.mul(sigma,Q.parse(q)) for q in row] for row in rm['Coefficients']],
  LeftTargets=[(b,i) for i in range(b['ExpectedRows'])],
  RightTargets=[(engine.sector(g,[0,0],zero),i) for g in [[3,1,0],[2,0,2]]
   for i in range(engine.sector(g,[0,0],zero)['ExpectedRows'])],Beta=beta)
 rows,packets=engine.raw_rows(a,b,maps)
 # The new full-trace normalization and the established single-component
 # normalization must produce identical rows up to this exact nonzero factor.
 factor=Q.scale(c,F(16));assert Q.mul(factor,Q.parse(raw['InvariantProjectionFactor']))==sigma
 previous=[]
 for re,im in zip(raw['Rows'][::2],raw['Rows'][1::2]):
  values={}
  for j,q in re:values[j]=Q.parse(q+['0','0'])
  for j,q in im:
   value=values.get(j,Q.ZERO);values[j]=Q.add(value,Q.parse(['0','0']+q))
  previous.append({j:Q.mul(factor,q) for j,q in values.items() if any(q)})
 assert rows==previous,'General trace normalization differs from audited scalar Gram rows'
 result=dict(Passed=True,AllReferenceRowsReplayed=True,ComplexRows=len(rows),
   ActualCGTransposePhase=Q.serial(sigma),RelativeNormalization=Q.serial(factor),PacketProof=packets)
 save('scalar-reference-replay.json',result)
 return result


def run(color=(0,0)):
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_project_p4 import certify_increment
 kernel=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 # The pinned legacy loader also installs the existing science dependency
 # paths. Load it before importing the component algebra (including sympy).
 from source.ch04.full_color_rotation import ward as W
 engine=GramTransport(kernel,W,CoefficientOracle(kernel,W),progress);Q=engine.Q
 progress('checking-general-trace-against-completed-scalar-reference',Color=color)
 reference=scalar_reference(engine)
 a=engine.sector([3,0,0],color,[1,0,0,0]);b=engine.sector([3,0,1],color,[0,0,0,1])
 progress('building-general-reduced-actions',Color=color,LeftRows=a['ExpectedRows'],RightRows=b['ExpectedRows'])
 available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))//1024**2
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),4,max(0,(available-16)//16));assert workers>=1
 maps=engine.action_maps(a,b,workers=workers)
 save('exact-action-maps.json',dict(Passed=True,
   Left=[[Q.serial(q) for q in row] for row in maps['Left']],
   Right=[[Q.serial(q) for q in row] for row in maps['Right']],
   LeftTargets=[dict(SectorID=s['ID'],Row=i) for s,i in maps['LeftTargets']],
   RightTargets=[dict(SectorID=s['ID'],Row=i) for s,i in maps['RightTargets']],
   AllActionPolynomialCoefficientsReplayed=maps['AllActionPolynomialCoefficientsReplayed'],
   ExactActionIdentityCertified=True,ProjectionMode=maps['ProjectionMode'],
   LocalProjectionCertificates=engine.local_projection.proofs if engine.local_projection else [],VertexID=maps['VertexID']))
 rows,packets=engine.raw_rows(a,b,maps);real=engine.real_rows(rows)
 save('raw-real-ward-rows.json',dict(Passed=True,Rows=real,Color=color,SourceGrade=[6,0,1],
  LeftSpin=a['Spin'],RightSpin=b['Spin'],ExactActionIdentityCertified=True,
  AllActionPolynomialsReplayed=maps['AllActionPolynomialCoefficientsReplayed'],
  ActualComponentMetricsUsed=True,NoNewHighestWeightSpaceBuilt=True,
  SourceSectorComplete=False,**packets))
 progress('combined-finite-chart-rank',Color=color)
 p4=read(H/'p4-batch-v3-complete/raw-real-ward-rows.json')
 base=read(H/'scalar-gram-batch-v1-complete/raw-real-ward-rows.json')
 assert p4['Passed'] and base['Passed']
 rank=certify_increment(p4['Rows']+base['Rows']+real);save('combined-rank-proof.json',rank)
 summary={k:v for k,v in rank.items() if k not in ['RestrictedNewRows','ExactNewRowCombinationWitnesses']}
 save('result.json',dict(Passed=True,Color=color,LeftSpin=a['Spin'],RightSpin=b['Spin'],
  ScalarReferencePassed=reference['Passed'],SourceRows=len(rows),Workers=workers,
  CombinedRank=rank['AugmentedFiniteOuterExactRank'],NewIndependentRows=rank['AugmentedFiniteOuterExactRank']-1379,
  RankSummary=summary,NoGlobalCoefficientMinorBuilt=True,ExactActionIdentityCertified=True,
  AllActionPolynomialCoefficientsReplayed=maps['AllActionPolynomialCoefficientsReplayed'],
  PhysicalDomainCertifiedUnconditionally=False,FullHighWardExtensionComplete=False,
  NewSDPStarted=False,Seconds=time.monotonic()-START))


def main():run()
if __name__=='__main__':main()
