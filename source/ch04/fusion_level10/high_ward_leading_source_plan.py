"""Plan an inexpensive independent-source selection for the contact-free X8 psi sector."""
import hashlib,json,os,random,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_source_oracle import SourceOracle
 from high_ward_source_pruning import admission
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W),cache_directory=S/'action-cache')
 cfg=read(HERE/'general-task.json') if (HERE/'general-task.json').is_file() else {}
 grade=cfg.get('Grade',[8,0,1]);planpath=H/'incremental-reuse-plan-v1.json';stage=next(s for s in read(planpath)['Stages'] if s['Grade']==grade)
 dimension=stage['CharacterSources'];assert stage['Weight']==19 and stage['Stage']=='B-boundary-action'
 structural=admission(tuple(stage['LeftGrade']),tuple(stage['RightGrade']),0,dimension)
 if cfg.get('NoRedundancyByCharacter'):
  assert stage['SpanningRowProducts']==dimension and structural['ContactsStrictlyAbsent']
  # Disjoint species give an actual PBW tensor-product isomorphism, rather
  # than just a surjection. Keep every channel, including implicit CGs.
  selected=[dict(Channel=c,LeftRow=li,RightRow=ri) for c in stage['Channels'] for li in range(c['LeftRows']) for ri in range(c['RightRows'])]
  assert len(selected)==dimension
  data=dict(Passed=True,Grade=grade,SelectedSources=selected,CharacterUpperBound=dimension,OriginalSourceProducts=dimension,
    ExactPBWIsomorphism=True,ContactsStrictlyAbsent=True,AllProductSourcesRetained=True,SourcePruningCertified=True,
    MissingCGChannelsRetained=True,NoConjugateChannelDropped=True,InputPlanSHA256=sha(planpath),WardEquationsGenerated=False)
  (S/'selected-source-basis.json').write_text(json.dumps(data,separators=(',',':')))
  (S/'result.json').write_text(json.dumps(dict(Passed=True,Grade=grade,IndependentSources=dimension,CharacterTarget=dimension,
    SourcePruningCertified=True,CompleteLeadingSourceBasis=True,NoRedundancyByCharacter=True,SelectedBasisSHA256=sha(S/'selected-source-basis.json'),
    ImplicitCGProjectionStillRequired=True,WardRowsActuallyProjected=False)))
  return
 priorroot=H/cfg['PriorPlanRoot'] if cfg.get('PriorPlanRoot') else None
 prior=read(priorroot/'leading-source-plan.json') if priorroot else None
 probe_target=cfg.get('ProbeTarget',max(512,(4*dimension+2)//3));budget=cfg.get('CandidateBudget',min(stage['SpanningRowProducts'],3*dimension))
 candidates=[];missing=[]
 for channel in stage['Channels']:
  key=('spin',tuple(channel['RightSpin']),(0,0,0,1),tuple(channel['LeftSpin']))
  if E.vertices.get(key) not in E.available_vertices:missing.append(channel);continue
  lm=E.sym.sector(channel['LeftSector'])['OutputComponentMetricFactors'];rm=E.sym.sector(channel['RightSector'])['OutputComponentMetricFactors']
  cost=len(lm['Color'])*len(lm['Spin'])*len(rm['Spin'])
  candidates.append((cost,channel))
 candidates.sort(key=lambda t:(t[0],t[1]['LeftColor'],t[1]['LeftSpin'],t[1]['LeftSector'],t[1]['RightSector']))
 channels=[];columns=[]
 for cost,channel in candidates:
  index=len(channels);channels.append(dict(Channel=channel,EstimatedCost=cost))
  for li in range(channel['LeftRows']):
   for ri in range(channel['RightRows']):
    if len(columns)<budget:columns.append(dict(ChannelIndex=index,LeftRow=li,RightRow=ri))
  if len(columns)>=budget:break
 assert columns,('No audited CG channel is currently available for this grade',grade)
 if prior:
  assert prior['Grade']==grade and prior['Prime']==1000033 and len(columns)>len(prior['CandidateColumns'])
  assert columns[:len(prior['CandidateColumns'])]==prior['CandidateColumns']
  assert channels[:len(prior['Channels'])]==prior['Channels']
 alpha=E.hw('spin',(0,0,0,1));needed=tuple(-w for w in E.oracle.rep_weight('spin',(0,0,0,1),alpha));rng=random.Random(80376376)
 sources=[SourceOracle(E.oracle,c['Channel'],E.vertices) for c in channels];components=[]
 for source in sources:
  pairs=[(li,ri) for li in range(len(source.lmeta['OutputComponentMetricFactors']['Spin'])) for ri,c in source.coupling(li,alpha)]
  assert pairs;components.append(pairs)
 probes=list(prior['Probes']) if prior else [];seen={tuple(map(tuple,m)) for m in probes};attempts=0;started=time.monotonic()
 while len(probes)<probe_target and attempts<200000:
  column=columns[attempts%len(columns)];attempts+=1;index=column['ChannelIndex'];channel=channels[index]['Channel'];source=sources[index]
  li,ri=rng.choice(components[index]);ci=rng.randrange(len(source.lmeta['OutputComponentMetricFactors']['Color']))
  lm=E.local_projection.sample(channel['LeftSector'],column['LeftRow'],ci,li,rng)
  rm=E.local_projection.sample(channel['RightSector'],column['RightRow'],ci,ri,rng)
  if lm is None or rm is None:continue
  lm=E.oracle.dagger_preimage(lm)[0];mon=tuple(tuple(sorted(a+b)) for a,b in zip(lm,rm))
  if len(set(mon[2]))!=len(mon[2]):continue
  assert tuple(map(len,mon))==tuple(grade) and E.oracle.weight(mon)==(0,0)+needed
  if mon in seen:continue
  seen.add(mon);probes.append(list(map(list,mon)))
  if len(probes)%32==0:(S/'progress.json').write_text(json.dumps(dict(Stage='sampling-leading-spinor-coefficient-functionals',Completed=len(probes),Total=probe_target,Seconds=time.monotonic()-started)))
 assert len(probes)==probe_target
 data=dict(Passed=True,Grade=grade,LeftGrade=stage['LeftGrade'],RightGrade=stage['RightGrade'],Alpha=alpha,CharacterDimension=dimension,OriginalProducts=stage['SpanningRowProducts'],
  CandidateColumns=columns,Channels=channels,Probes=probes,ProbeWeight=(0,0)+needed,
  Prime=1000033,StructuralContactProof=structural,MissingCGChannels=len(missing),MissingCGChannelRecords=missing,
  MissingCGsNotSetToZero=True,PruningEnabledOnlyAfterFullRankMinor=True,
  InputPlanSHA256=sha(planpath),SourceOracleSHA256=sha(HERE/'high_ward_source_oracle.py'))
 if prior:
  previous_basis=H/cfg.get('PriorSelectionRoot','general-leading-source-join-v1-complete')/'selected-source-basis.json';previous=read(previous_basis)
  assert previous['Passed'] and previous['PlanSHA256']==sha(priorroot/'leading-source-plan.json')
  data.update(PriorPlanRoot=str(priorroot),PriorPlanSHA256=sha(priorroot/'leading-source-plan.json'),PriorCandidateColumns=len(prior['CandidateColumns']),PriorProbeCount=len(prior['Probes']),
    ReuseProbeFiles=previous['InputFiles'],PriorShardLabels=cfg.get('PriorShardLabels',['general-leading-source-s'+str(i).zfill(2)+'-v1' for i in range(1,5)]))
 (S/'leading-source-plan.json').write_text(json.dumps(data,separators=(',',':')))
 result=dict(Passed=True,Grade=grade,CandidateColumns=len(columns),CandidateChannels=len(channels),Probes=len(probes),TargetRank=dimension,
  OriginalProducts=stage['SpanningRowProducts'],PlanSHA256=sha(S/'leading-source-plan.json'),ContactsStrictlyAbsent=structural['ContactsStrictlyAbsent'],
  SourcePruningCertified=False,NoNewHighestWeightBasis=True,NewSDPStarted=False)
 (S/'result.json').write_text(json.dumps(result))
if __name__=='__main__':main()
