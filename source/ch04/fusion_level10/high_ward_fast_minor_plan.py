"""Plan parallel coefficient probes, reusing every archived exact minor row."""
import hashlib,json,os,random,sys,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_cached_projection import prefix_field
 cfg=read(HERE/'general-task.json');grade=cfg['Grade'];paused=read(H/'legacy-preparation-paused-v1.json')
 checkpoint=next(c for c in paused['Checkpoints'] if c['Task']['Role']=='minor' and c['Task']['Submission']['Task']['Grade']==grade)
 archive=Path(checkpoint['Archive']);assert sha(archive)==checkpoint['SHA256']
 with zipfile.ZipFile(archive) as z:
  name=next(n for n in z.namelist() if Path(n).name=='minor-progress-rows.json');old=json.loads(z.read(name))
 assert len(old['Rows'])==checkpoint['Metadata']['Rank'] and old['InputFingerprint']==checkpoint['Metadata']['InputFingerprint']
 tag='-'.join(map(str,grade));hp=R/'hermitian-entry-maps'/(tag+'.json');h=read(hp);hr=read(hp.with_name(tag+'.result.json'))
 assert h['Passed'] and hr['Passed'] and sha(hp)==hr['OutputSHA256'];rawpath=R/h['SourceMap'];assert sha(rawpath)==h['SourceMapSHA256']
 m=h['Moments'];assert m==checkpoint['Task']['Submission']['Task']['Dimension']
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W));entries=prefix_field(rawpath,'Entries');blocks={b['ID']:(i,b) for i,b in enumerate(E.blocks)}
 operators=[];locations=[]
 for selected in h['ChosenEntryIndices']:
  e=entries[selected];bi,b=blocks[e['Block']]
  def find(prefix):return next((i,row) for i,row in enumerate(b['Rows']) if row['SectorID']==e[prefix+'SectorID'] and row['SectorRow']==e[prefix+'SectorRow'])
  li,l=find('Left');ri,r=find('Right');operators.append(dict(Block={key:b[key] for key in ['Color','Spin','RepresentationDimension']},Left=l,Right=r));locations.append([bi,li,ri])
 assert len(operators)==m
 from high_ward_probe_cost import split_cost
 rng=random.Random(920261211+sum((i+1)*v for i,v in enumerate(grade)));seen={tuple(map(tuple,r['Monomial'])) for r in old['Rows']};probes=[];attempt=0;target=2*(m-len(old['Rows']))+128;pool_target=3*target
 while len(probes)<pool_target:
  assert attempt<max(100000,1000*pool_target),'Parallel minor probe sampling exhausted'
  op=operators[attempt%m];attempt+=1;l,r=op['Left'],op['Right'];sid=r['SectorID'] if l['SectorID']=='vacuum' else l['SectorID'];metric=E.sym.sector(sid)['OutputComponentMetricFactors'];ci=rng.randrange(len(metric['Color']));si=rng.randrange(len(metric['Spin']))
  def sample(row):return ((),(),()) if row['SectorID']=='vacuum' else E.local_projection.sample(row['SectorID'],row['SectorRow'],ci,si,rng)
  lm,rm=sample(l),sample(r)
  if lm is None or rm is None:continue
  lm=E.oracle.dagger_preimage(lm)[0]
  if set(lm[2])&set(rm[2]):continue
  mon=tuple(tuple(sorted(a+b)) for a,b in zip(lm,rm))
  if mon in seen:continue
  assert tuple(map(len,mon))==tuple(grade) and not any(E.oracle.weight(mon));seen.add(mon);probes.append(list(map(list,mon)))
  if len(probes)%64==0:(S/'progress.json').write_text(json.dumps(dict(Stage='planning-low-split-cost-parallel-probes',Grade=grade,Completed=len(probes),Total=pool_target)))
 probes.sort(key=lambda mon:(split_cost(mon),mon));reserved=probes[target:];probes=probes[:target]
 inputs=dict(HermitianMap=sha(hp),SourceMap=h['SourceMapSHA256'],GramPlan=sha(R/'gram-contraction-plan.json'),RowGaugeIndex=sha(R/'rational-gauge-v2-index.json'))
 data=dict(Passed=True,Grade=grade,Dimension=m,SelectedOriginalEntries=h['ChosenEntryIndices'],Operators=operators,Locations=locations,Probes=probes,PriorRows=old['Rows'],
   Prime=1000033,InputHashes=inputs,ArchivedCheckpointSHA256=checkpoint['SHA256'],ArchivedCheckpointFingerprint=old['InputFingerprint'],
   ExistingExactRowsReused=len(old['Rows']),OldGlobalMinorCoordinatorRestarted=False,ScientificInputFilesChanged=False,
   ProbeCostOrder='ascending product of bosonic multiplicities plus one',CandidatePool=pool_target,
   ReservedHigherCostProbes=reserved,ChosenProbeCosts=[split_cost(mon) for mon in probes],NoInvariantBasisColumnDropped=True)
 (S/'parallel-minor-plan.json').write_text(json.dumps(data,separators=(',',':')))
 (S/'result.json').write_text(json.dumps(dict(Passed=True,Grade=grade,Dimension=m,ExistingExactRowsReused=len(old['Rows']),NewProbes=len(probes),PlanSHA256=sha(S/'parallel-minor-plan.json'))))
if __name__=='__main__':main()
