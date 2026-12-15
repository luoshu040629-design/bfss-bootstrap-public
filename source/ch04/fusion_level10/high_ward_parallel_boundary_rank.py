"""Merge projected channels, loading the old exact affine map only once."""
import gzip,hashlib,json,multiprocessing,os,sys,time
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
D=R/'full-generation-20261130/contact-repair-v2';FROOT=R/'finite-norm-sdp-20261204'
START=time.monotonic();BACK={};FREE=set();RELEASED=[];GAUGES=[];BASIS=[];A=None
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def serial(row):return [[j,[str(x) for x in q]] for j,q in sorted(row.items())]
def restrict(task):
 from high_ward_shared_restriction import substitute,reduce_rows
 index,raw=task;original={j:A.parse(q) for j,q in raw}
 row,gauge=substitute(original,BACK,FREE,RELEASED,GAUGES,A)
 # Preserve both actions explicitly if a future batch meets hidden directions.
 # No quotient or physical rank is claimed in that case.
 reduced=reduce_rows(row,BASIS,A)
 return index,serial(reduced),[[str(x) for x in q] for q in gauge]
def main():
 global A,BACK,FREE,RELEASED,GAUGES,BASIS
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 import ward_auxiliary as field
 A=field
 from high_ward_native_q2 import activate
 native=activate(A);save('native-field-regression.json',native)
 cfg=read(HERE/'general-task.json') if (HERE/'general-task.json').is_file() else {}
 lower=bool(cfg.get('LowerContactAudit'));planpath=H/cfg.get('SourceManifest','parallel-boundary-projections-ready-v1.json');plan=read(planpath);assert plan['Passed']
 rows=[];locations=[];sources=[]
 for task in plan['Sources']:
  path=Path(task['Path']);assert sha(path)==task['SHA256'];raw=read(path);assert raw['Passed']
  if lower:
   grade=raw.get('SourceGrade',raw.get('Task',{}).get('SourceGrade'));assert grade in plan['LowerSourceGrades'] and raw['AllQuantumContactsIncluded']
  else:assert raw['SourceGrade']==[2,3,1] and raw['AllQuantumContactsIncluded']
  for index,row in enumerate(raw['Rows']):locations.append([len(sources),index]);rows.append(row)
  sources.append(task)
 if lower:assert sources and rows and set(tuple(read(Path(s['Path'])).get('Task',{}).get('SourceGrade',read(Path(s['Path'])).get('SourceGrade',[]))) for s in sources)==set(map(tuple,plan['LowerSourceGrades']))
 else:assert len(sources)==9 and len(rows)==104
 progress('loading-shared-old-affine-map-once',Rows=len(rows),Channels=len(sources))
 elpath=D/'global-Ward/global-elimination-index.json';el=read(elpath)
 assert el['Passed'] and el['ExactRankCertified'] and el['IndependentEqualityRank']==1315
 FREE=set(el['FreeOriginalCoordinates'])
 for component in el['Components']:
  path=R/component['Path'];assert sha(path)==component['SHA256']
  with gzip.open(path,'rt') as stream:
   next(stream)
   for line in stream:
    d=json.loads(line);back={j:A.parse(q) for j,q in d['Entries']};assert set(back)<=FREE
    BACK[d['Coordinate']]=back
 fixedpath=FROOT/'finite-ward-gap-physical-fixed-v1/result.json';fixed=read(fixedpath)
 assert fixed['Passed'] and fixed['AllOldPhysicalFreeCoordinatesUnchanged'];group=fixed['Groups'][0]
 path=Path(group['KernelPath']);assert sha(path)==group['KernelSHA256']
 with gzip.open(path,'rt') as stream:vectors=json.load(stream)['Vectors']
 assert len(vectors)==3;RELEASED=[{j:A.parse(q) for j,q in v} for v in vectors]
 finite=read(H.parent/'finite-norm-sdp-20261204/finite-moment-coordinates.json');safe=read(FROOT/'finite-ward-sdp-v1/chart.json')
 GAUGES=[{j:A.parse(q) for j,q in vector} for vector in [finite['Direction'],safe['GaugeDirection']]]
 basepath=H/'general-stageA-rank-join-v1-complete/incremental-affine-equalities.json';base=read(basepath)
 assert base['Passed'] and len(base['Rows'])==1258
 BASIS=sorted(({j:A.parse(q) for j,q in row} for row in base['Rows']),key=min)
 prior_rank=2570
 if lower:
  prior=read(H/'general-parallel-boundary-rank-v1-complete/combined-boundary-basis.json');assert prior['Passed'] and prior['CombinedExactRank']==2622
  BASIS=sorted(BASIS+[{j:A.parse(q) for j,q in row} for row in prior['Rows']],key=min);prior_rank=2622
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);restricted={};actions={}
 progress('parallel-shared-affine-substitution-and-basis-reduction',Completed=0,Total=len(rows),Workers=workers)
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for index,row,gauge in pool.imap_unordered(restrict,enumerate(rows),chunksize=1):
   restricted[index]=row;actions[index]=gauge
   progress('parallel-shared-affine-substitution-and-basis-reduction',Completed=len(restricted),Total=len(rows),Workers=workers)
 hidden=[i for i in actions if any(any(A.parse(q)) for q in actions[i])]
 save('restricted-combined-rows.json',dict(Passed=True,Rows=[restricted[i] for i in range(len(rows))],
    SourceFiles=sources,InputRowLocations=locations,HiddenDirectionActions=[[i,actions[i]] for i in sorted(actions)],
    ReleasedFormalDirectionsRetained=True,OldAffineMapSHA256=sha(elpath),StageABasisSHA256=sha(basepath),
    FixedFiniteKernelProofSHA256=sha(fixedpath),AuxiliaryVariablesSetToZero=False))
 if hidden:
  save('result.json',dict(Passed=True,Channels=len(sources),RealRows=len(rows),CombinedRankCertified=False,
     JointHiddenGramNullEliminationRequired=True,AffectedRows=hidden,NewSDPStarted=False));return
 from high_ward_q2_rref import exact_rref
 data=[{j:tuple(Fraction(x) for x in q) for j,q in restricted[i]} for i in range(len(rows))]
 progress('single-exact-rank-calculation-for-all-projected-channels',Rows=len(data))
 extra,proof=exact_rref(data,threads=workers);rank=prior_rank+len(extra)
 if not lower:assert rank>=2582
 save('combined-boundary-basis.json',dict(Passed=True,Rows=[serial(row) for row in extra],Proof=proof,
    PriorExactRank=prior_rank,AdditionalIndependentRows=len(extra),CombinedExactRank=rank,
    Sources=sources,AllInputRowsReplayed=True,NoIndividualRanksAdded=True))
 if lower:save('lower-contact-span-proof.json',dict(Passed=True,LowerSourceGrades=plan['LowerSourceGrades'],AllLowerContactWardRowsIncluded=True,
    AllRowsExactlyReplayed=True,PriorExactRank=prior_rank,NewIndependentRows=len(extra),CombinedExactRank=rank,
    OldLowerWardCoverageAssumed=False,ExtraLowerWardBasisPath='combined-boundary-basis.json',NewLowerWardBasisSHA256=sha(S/'combined-boundary-basis.json'),
    PureLeadingSourcePruningRequiresRetainingThisFullBasis=True,PhysicalDomainAssumptionsUnchanged=True))
 save('result.json',dict(Passed=True,Channels=len(sources),SourceProducts=len(rows)//2,RealRows=len(rows),CombinedRankCertified=True,
    PriorExactRank=prior_rank,AdditionalIndependentRows=len(extra),CombinedExactRank=rank,LowerContactAudit=lower,
    SharedAffineMapLoadedOnce=True,SharedStageABasisLoadedOnce=True,AllInputRowsReplayed=True,
    HiddenGramNullDirectionsAnnihilated=True,AuxiliaryVariablesSetToZero=False,Workers=workers,
    OldEqualitiesNotReeliminated=True,FullHighWardExtensionComplete=False,NewSDPStarted=False,
    Seconds=time.monotonic()-START))
if __name__=='__main__':main()
