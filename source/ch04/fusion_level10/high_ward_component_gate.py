"""Compare a CG-free component Ward construction with an audited CG trace."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(p):return json.loads(p.read_text())
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))


def main():
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 kernel=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 engine=GramTransport(kernel,W,CoefficientOracle(kernel,W),progress,cache_directory=S/'action-cache');Q=engine.Q
 a=engine.sector([4,0,0],[1,1],[2,1,0,0]);b=engine.sector([3,0,1],[1,1],[2,0,0,1])
 tag=hashlib.sha256((a['ID']+b['ID']).encode()).hexdigest()[:20]
 source=next(H/('general-stageA-s'+str(i).zfill(2)+'-v1-complete/pairs/'+tag+'/raw-real-ward-rows.json')
             for i in range(1,9) if (H/('general-stageA-s'+str(i).zfill(2)+'-v1-complete/pairs/'+tag+'/raw-real-ward-rows.json')).is_file())
 previous=read(source);assert previous['Passed']
 maps=engine.component_action_maps(a,b);rows,proof=engine.raw_rows(a,b,maps)
 reference=[]
 for re,im in zip(previous['Rows'][::2],previous['Rows'][1::2]):
  row={}
  for j,q in re:row[j]=Q.parse(q+['0','0'])
  for j,q in im:row[j]=Q.add(row.get(j,Q.ZERO),Q.parse(['0','0']+q))
  reference.append({j:q for j,q in row.items() if any(q)})
 assert len(reference)==len(rows)
 ratio=None
 for actual,old in zip(rows,reference):
  for j,q in old.items():
   if any(q):ratio=Q.mul(actual.get(j,Q.ZERO),kernel.legacy.S.inv(q));break
  if ratio is not None:break
 assert ratio is not None and any(ratio),'The comparison channel must have a nonzero invariant component'
 for actual,old in zip(rows,reference):
  expected={j:Q.mul(ratio,q) for j,q in old.items() if any(q)}
  assert actual==expected,'Single-component Schur projection differs from the full cached CG trace'
 save('projection-certificates.json',dict(Passed=True,Certificates=engine.local_projection.proofs))
 save('raw-real-ward-rows.json',dict(Passed=True,Rows=engine.real_rows(rows),ComponentWard=True,**proof))
 save('result.json',dict(Passed=True,FullTraceRowsCompared=len(rows),AllCoordinatesMatchedExactly=True,
  Ratio=Q.serial(ratio),ReferencePath=str(source),ReferenceSHA256=hashlib.sha256(source.read_bytes()).hexdigest(),
  HighestLocalWeightSpaceDimension=max(p['LocalDimension'] for p in engine.local_projection.proofs),
  CompatibleComponentsTested=maps['CompatibleComponentsTested'],NoCGConstructionRequired=True,
  NoGlobalCoefficientMinorBuilt=True,FullHighWardExtensionComplete=False,NewSDPStarted=False,
  Seconds=time.monotonic()-START))
if __name__=='__main__':main()
