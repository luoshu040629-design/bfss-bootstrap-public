"""Merge completed d19 rows; certify physical consequences without domain shortcuts."""
import gzip,hashlib,json,multiprocessing,os,sys,time
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
D=R/'full-generation-20261130/contact-repair-v2';FROOT=R/'finite-norm-sdp-20261204'
A=None;BACK={};FREE=set();RELEASED=[];GAUGES=[];BASIS=[];START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for block in iter(lambda:f.read(1024**2),b''):h.update(block)
 return h.hexdigest()
def serial(row):return [[j,[str(x) for x in q]] for j,q in sorted(row.items())]
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def restrict(task):
 from high_ward_shared_restriction import substitute,reduce_rows
 from high_ward_joint_nuisance import split_raw,attach_actions
 index,raw=task;original={j:A.parse(q) for j,q in raw};physical,aux=split_raw(original,A)
 row,actions=substitute(physical,BACK,FREE,RELEASED,GAUGES,A)
 row=reduce_rows(row,BASIS,A);row=attach_actions(row,aux,actions,A)
 return index,serial(row)
def main():
 global A,BACK,FREE,RELEASED,GAUGES,BASIS
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 import ward_auxiliary as field
 A=field
 from high_ward_native_q2 import activate
 from high_ward_q2_rref import exact_rref
 from high_ward_joint_nuisance import physical_consequences
 from finite_field import sqrt_mod
 from flint import nmod_mat,ctx
 save('native-field-regression.json',activate(A));workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);ctx.threads=1
 cfg=read(HERE/'general-task.json') if (HERE/'general-task.json').is_file() else {}
 # Freeze the exact three completed sectors. Later cohorts get a new immutable merge.
 rows=[];sectors=[];sources=[];raw_groups={}
 cohorts=cfg.get('Cohorts',[['015',163],['231',315],['123',664]])
 allowed={'015':163,'231':315,'123':664,'421':1117,'801':376,'611':1175,'205':1113,'503':2455,'313':3095}
 assert cohorts and len({tag for tag,count in cohorts})==len(cohorts)
 for tag,count in cohorts:
  assert allowed[tag]==count
  receipt=read(H/('homogeneous-'+tag+'-complete-v1.json'));assert receipt['Passed'] and receipt['SourceCoverageComplete']
  group=[];indices=set()
  for record in receipt['Sources']:
   path=Path(record['Path']);assert sha(path)==record['SHA256'];raw=read(path)
   assert raw['Passed'] and raw['AllQuantumContactsIncluded'] and raw['NoUndefinedMomentAssignedZero']
   assert raw['ConditionalWeakDomainEstimate']['FiniteCombinedExpectationUnderAssumptions'] and raw['ConditionalWeakDomainEstimate']['BoundaryVanishesUnderAssumptions']
   assert not indices.intersection(raw['SelectedSourceIndices']);indices.update(raw['SelectedSourceIndices'])
   group.extend(raw['Rows']);sources.append(record)
  assert sorted(indices)==list(range(count)) and len(group)==2*count
  raw_groups[tag]=group;rows.extend(group);sectors.extend([tag]*len(group))
 input_count=2*sum(count for tag,count in cohorts);assert len(rows)==input_count
 # One split-prime lower bound per sector is diagnostic, never a deletion certificate.
 checks={};p=1000033;r2=sqrt_mod(2,p)
 for tag,group in raw_groups.items():
  columns=sorted({j for row in group for j,q in row});pos={j:i for i,j in enumerate(columns)}
  finite=nmod_mat(len(group),len(columns),p)
  for i,row in enumerate(group):
   for j,q in row:
    a,b=map(Fraction,q);finite[i,pos[j]]=(a.numerator*pow(a.denominator,-1,p)+r2*b.numerator*pow(b.denominator,-1,p))%p
  _,rank=finite.rref();checks[tag]=dict(RawRealRows=len(group),ModularRankLowerBound=rank,ComplexSourceCount=len(group)//2,Prime=p)
 save('completed-sector-modular-ranks.json',dict(Passed=True,Sectors=checks,NoRedundancyInferredFromSinglePrime=True))
 raw_groups.clear();group=None;del finite
 selected_input_indices=list(range(input_count));raw_selection=None
 if cfg.get('SelectExactRawRowsBeforeAffine'):
  from high_ward_raw_row_selection import select_original_rows,native_regression
  save('raw-row-selection-native-gate.json',native_regression())
  raw_backend=exact_rref
  if cfg.get('SplitRawConnectedComponents'):
   from high_ward_disconnected_rref import exact_rref as raw_backend,native_regression as block_regression
   save('disconnected-raw-rref-native-gate.json',block_regression())
  progress('certifying-original-row-span-before-affine-substitution',InputRows=input_count)
  data=[{j:tuple(Fraction(x) for x in q) for j,q in raw if any(Fraction(x) for x in q)} for raw in rows]
  selected_input_indices,raw_selection=select_original_rows(data,raw_backend,workers)
  raw_selection.update(Sources=sources,NoProjectionSourceOmitted=True)
  save('exact-raw-row-selection.json',raw_selection)
  rows=[rows[i] for i in selected_input_indices];sectors=[sectors[i] for i in selected_input_indices]
  del data
  ctx.threads=1
  if cfg.get('RawSelectionOnly'):
   save('result.json',dict(Passed=True,RawRowSelectionOnly=True,CompletedRealRows=input_count,
    ExactSelectedOriginalRows=len(rows),Cohorts=cohorts,ExactRawRowSelectionSHA256=sha(S/'exact-raw-row-selection.json'),
    EveryOriginalRawRowExactlySpanned=True,NoAffineSubstitutionRepeated=True,
    NoPendingProjectionSourceOmitted=True,NoNewPhysicalRankClaim=True,Seconds=time.monotonic()-START))
   return
 basepaths=[H/'general-stageA-rank-join-v1-complete/incremental-affine-equalities.json',H/'general-parallel-boundary-rank-v1-complete/combined-boundary-basis.json',H/'general-lower-contact-rank-v1-complete/combined-boundary-basis.json']
 for path in basepaths:
  d=read(path);assert d['Passed'];BASIS.extend({j:A.parse(q) for j,q in row} for row in d['Rows'])
 BASIS.sort(key=min);assert len(BASIS)==1311 and len({min(row) for row in BASIS})==1311 and all(row[min(row)]==A.ONE for row in BASIS)
 elpath=D/'global-Ward/global-elimination-index.json';el=read(elpath);assert el['Passed'] and el['IndependentEqualityRank']==1315;FREE=set(el['FreeOriginalCoordinates'])
 progress('loading-shared-affine-map-once',Rows=len(rows),OriginalRows=input_count,PriorPhysicalRank=2623)
 for c in el['Components']:
  path=R/c['Path'];assert sha(path)==c['SHA256']
  with gzip.open(path,'rt') as f:
   next(f)
   for line in f:
    d=json.loads(line);BACK[d['Coordinate']]={j:A.parse(q) for j,q in d['Entries']}
 fixed=read(FROOT/'finite-ward-gap-physical-fixed-v1/result.json');kpath=Path(fixed['Groups'][0]['KernelPath']);assert fixed['Passed'] and sha(kpath)==fixed['Groups'][0]['KernelSHA256']
 with gzip.open(kpath,'rt') as f:RELEASED=[{j:A.parse(q) for j,q in v} for v in json.load(f)['Vectors']]
 assert len(RELEASED)==3
 finite=read(H.parent/'finite-norm-sdp-20261204/finite-moment-coordinates.json');safe=read(FROOT/'finite-ward-sdp-v1/chart.json')
 GAUGES=[{j:A.parse(q) for j,q in v} for v in [finite['Direction'],safe['GaugeDirection']]]
 if cfg.get('BenchmarkCompiledRestriction'):
  from high_ward_compiled_restriction import CompiledRestriction
  indices=[0,80,200,326,500,700,956,1200,1600,2000,2200,2283]
  progress('compiling-fixed-affine-and-prior-rank-map',SampleRows=len(indices));t=time.monotonic()
  compiled=CompiledRestriction(BACK,FREE,RELEASED,GAUGES,BASIS,A)
  used={j for i in indices for j,q in rows[i] if j<6654}
  for j in sorted(used):compiled.raw_rule(j)
  setup=time.monotonic()-t;progress('benchmarking-legacy-shared-substitution',SetupSeconds=setup,CompiledRawCoordinates=len(used));t=time.monotonic()
  legacy=[restrict((i,rows[i]))[1] for i in indices];old_seconds=time.monotonic()-t;t=time.monotonic()
  new=[serial(compiled.apply({j:A.parse(q) for j,q in rows[i]})) for i in indices];new_seconds=time.monotonic()-t
  assert old_seconds>0 and new_seconds>0 and legacy==new,'Compiled quotient changed an exact row'
  save('result.json',dict(Passed=True,SampleRows=len(indices),CompiledRawCoordinates=len(used),SetupSeconds=setup,
   LegacySeconds=old_seconds,CompiledSeconds=new_seconds,ApplicationSpeedRatio=old_seconds/new_seconds,
   EveryExactRowEqual=True,ReleasedAndAuxiliaryAndNullCoordinatesDistinct=True,AllScientificWorkersUnchanged=True,
   BenchmarkOnly=True,CompiledBackendProductionEnabled=False,Seconds=time.monotonic()-START));return
 restricted={}
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for i,row in pool.imap_unordered(restrict,enumerate(rows),chunksize=1):
   restricted[i]=row
   if len(restricted)%32==0 or len(restricted)==len(rows):progress('restricting-completed-rows-with-131-auxiliaries-and-two-null-actions',Completed=len(restricted),Total=len(rows))
 data=[{j:tuple(Fraction(x) for x in q) for j,q in restricted[i]} for i in range(len(rows))]
 cachemeta=dict(Passed=True,SourceSectors=sectors,Sources=sources,
  OriginalInputRows=input_count,SelectedOriginalRowIndices=selected_input_indices,ExactRawRowSelection=raw_selection,
  PriorPhysicalRank=2623,AuxiliaryColumns=list(range(-133,-2)),HiddenNullActionColumns=[-2,-1],ReleasedColumns=[6654,6655,6656],
  ThreeReleasedFormalDirectionsRestored=True,NoAuxiliaryOrNullParameterSetToZero=True,Old196CoupledRowsNotAssumedAdmitted=True)
 if cfg.get('CompactAffineCache'):
  from high_ward_compact_cache import write_cache
  cacheproof=write_cache(S/'restricted-affine-cache.jsonl.gz',(restricted[i] for i in range(len(rows))),cachemeta)
  save('restricted-affine-cache-reference.json',cacheproof)
 else:save('restricted-completed-joint-rows.json',dict(cachemeta,Rows=[restricted[i] for i in range(len(rows))]))
 # Exact restricted rows and the retained cache now contain everything
 # needed. Release the large fixed maps before characteristic-zero RREF.
 restricted.clear();BACK.clear();FREE.clear();RELEASED.clear();GAUGES.clear();BASIS.clear()
 import gc
 gc.collect()
 progress('exact-completed-joint-row-reduction',Rows=len(data))
 ctx.threads=workers
 joint_backend=exact_rref
 if cfg.get('SplitRestrictedConnectedComponents'):
  from high_ward_disconnected_rref import exact_rref as joint_backend
 reduced,proof=joint_backend(data,threads=workers);physical,nuisance=physical_consequences(reduced)
 save('complete-joint-echelon.json',dict(Passed=True,Rows=[serial(row) for row in reduced],Proof=proof,Sources=sources,
  PhysicalRows=len(physical),NuisanceRows=len(nuisance),NuisanceRowsRetainedForFutureCohorts=True))
 save('certified-completed-physical-basis.json',dict(Passed=True,Rows=[serial(row) for row in physical],Proof=proof,Sources=sources,
  PriorExactRank=2623,AdditionalIndependentPhysicalRows=len(physical),CombinedExactRank=2623+len(physical),
  JointNewRowRank=len(reduced),EliminatedNuisanceRank=len(nuisance),AllOriginalRowsSpannedExactly=True,
  OriginalRows=input_count,RestrictedRows=len(rows),ExactRawRowSelection=raw_selection,
  All2284RowsExactlyReplayed=(input_count==2284),
  UnadmittedLegacyCouplingsUsed=False,ConditionalWeakDomainAssumptionsUnchanged=True,PhysicalDomainCertifiedUnconditionally=False,
  NoPendingSourcePruned=True,FullLevel19ClosureClaim=False))
 # Preserve and audit the old couplings separately. No domain assumption is silently promoted.
 legacyroot=H/'general-aux-coupling-embed-v1-complete';legacyresult=read(legacyroot/'result.json');lp=legacyroot/'legacy-coupled-ward-rows-in-complete-chart.json'
 assert legacyresult['Passed'] and sha(lp)==legacyresult['CoupledRowsSHA256'];legacy=read(lp);assert legacy['All196OldCoupledRowsPreserved']
 save('legacy-coupling-domain-audit.json',dict(Passed=True,Rows=196,CoordinateEmbeddingVerified=True,
  OriginalComplexOperators=legacy['OriginalComplexOperators'],CoupledRowsRequireJointDomainAdmission=legacy['CoupledRowsRequireJointDomainAdmission'],
  PhysicalSDPAdmissionGranted=False,Reason='Existing coordinate embedding explicitly leaves joint domain admission pending; this merge does not enforce those rows'))
 save('result.json',dict(Passed=True,CompletedRealRows=input_count,RestrictedOriginalRows=len(rows),Cohorts=cohorts,
  ExactRawRowSelectionSHA256=sha(S/'exact-raw-row-selection.json') if raw_selection else None,
  PriorPhysicalRank=2623,JointNewRowRank=len(reduced),AuxiliaryAndNullRank=len(nuisance),
  CertifiedAdditionalPhysicalRank=len(physical),CertifiedPhysicalRank=2623+len(physical),AllInputRowsExactlyReplayed=True,
  PhysicalBasisSHA256=sha(S/'certified-completed-physical-basis.json'),RawSectorRankDiagnostics=checks,
  Legacy196CoupledRowsPreservedButNotAssumedAdmitted=True,NoPendingSourcePruned=True,NoSDPOrIslandClaim=True,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
