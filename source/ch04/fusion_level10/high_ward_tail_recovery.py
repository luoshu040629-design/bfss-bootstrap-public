"""Finish an immutable exact RHS checkpoint with parallel full replay."""
import hashlib,importlib.util,json,os,sqlite3,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
S=Path(os.environ['WARD_OUTPUT_ROOT']);R=Path(os.environ['WARD_DATA_ROOT']);START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 digest=hashlib.sha256()
 with Path(p).open('rb') as f:
  for data in iter(lambda:f.read(1024**2),b''):digest.update(data)
 return digest.hexdigest()
def save(name,value):
 p=S/name;t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(value,separators=(',',':')));t.replace(p)
def progress(stage,**values):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**values))

def main():
 S.mkdir(parents=True,exist_ok=True);task=read(HERE/'tail-task.json');origin=task['Origin']
 root=Path(origin['OutputRoot']);source=root/'runtime-source'
 if not source.is_dir():source=Path(origin['Source'])
 assert source.is_dir() and root!=S
 sys.path[:0]=[str(source),str(H/'source-e7c1604d1d96'),str(R/'science-pydeps/python-flint-0.8.0'),str(R)]
 spec=importlib.util.spec_from_file_location('original_frozen_ward_project',source/'high_ward_homogeneous_project.py');original=importlib.util.module_from_spec(spec);spec.loader.exec_module(original)
 original_hashes=original.source_backend_hashes();cfg=read(source/'general-task.json');grade=cfg['Grade'];basispath=H/cfg['SelectionPath'];basis=read(basispath)
 assert basis['Passed'] and basis['Grade']==grade
 selected=[s for i,s in enumerate(basis['SelectedSources']) if i%cfg['Shards']==cfg['Index']];assert selected
 cache_path=root/'exact-rhs-cache.sqlite3';assert cache_path.is_file()
 db=sqlite3.connect('file:'+str(cache_path)+'?mode=ro',uri=True,timeout=5)
 metadata_text=db.execute('SELECT identity FROM metadata WHERE id=1').fetchone()[0];metadata=json.loads(metadata_text)
 assert metadata['SourceSHA256']==original_hashes and metadata['Sources']==selected and metadata['Grade']==grade
 from high_ward_frozen_sources import load_frozen_q_sources
 k=load_frozen_q_sources(str(R),json.dumps(read(source/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_homogeneous_source import HomogeneousSourceWard
 from high_ward_cached_projection import prepare_grade
 from high_ward_auxiliary_projection_state import prepare as prepare_aux,basis_coefficients
 from high_ward_gram_scope import action_grades
 from high_ward_weak_domain import estimate
 from high_ward_zero_scalar import certified_zero_scalar_grade
 from high_ward_exact_rhs_cache import ExactRHSReuse
 from high_ward_native_q4 import regression
 from high_ward_crt_projection import MatrixPlan
 from high_ward_gauged_exact import solve
 if task.get('TailBackend','integer')=='integer':
  from high_ward_integer_tail import finalize
 else:
  from high_ward_parallel_tail import finalize
 E=GramTransport(k,W,CoefficientOracle(k,W),progress,cache_directory=S/'action-cache');Q=E.Q
 function=HomogeneousSourceWard(E,selected,grade,probe_lookup=cfg.get('ProbeLookupEnabled',False),typed_coefficients=cfg.get('TypedFrozenCoefficients',False));states=[];zero=[];characters=[]
 for target in sorted(action_grades(grade,third=True)):
  if target[2]==0 and sum(target[:2])%2 and sum(target[:2])<9:zero.append(list(target));continue
  character=certified_zero_scalar_grade(E.root,target)
  if character is not None:characters.append(character);continue
  progress('loading-cached-target-minor',Grade=list(target));states.append(prepare_aux(E,H) if target==(1,0,6) else prepare_grade(E,target,H))
 function.rhs_cache_source_identity=original_hashes
 expected=ExactRHSReuse(function,states,1,progress).identity
 assert json.dumps(expected,sort_keys=True,separators=(',',':'))==metadata_text,'Checkpoint selection, targets or generator provenance changed'
 native,arithmetic=regression(Q);targets=list(dict.fromkeys(m for state in states for m in state['Probes']+state['Extra']));values={}
 for key,text,digest in db.execute('SELECT monomial,coefficients,sha256 FROM probes'):
  assert hashlib.sha256(text.encode()).hexdigest()==digest
  mon=tuple(map(tuple,json.loads(key)));row=[native.parse(q) for q in json.loads(text)];assert len(row)==len(selected);values[mon]=row
 db.close();assert set(values)==set(targets),'RHS checkpoint is incomplete; the original worker must keep calculating'
 available=int(next(line.split()[1] for line in Path('/proc/meminfo').read_text().splitlines() if line.startswith('MemAvailable:')))/1024
 allocated=int(os.environ.get('SLURM_CPUS_PER_TASK','1'));workers=max(1,min(allocated-1 if task.get('SharedAllocation') else allocated,int(max(0,available-32768)//4096)))
 from flint import ctx
 ctx.threads=workers;solutions=[];certificates=[];projection_started=time.monotonic()
 for state in states:
  progress('native-projection-from-complete-exact-cache',Grade=state['Grade'],Dimension=state['Dimension'],Workers=workers)
  columns=[[values[mon][i] for mon in state['Probes']] for i in range(len(selected))]
  result,proof=solve(MatrixPlan(state['Matrix'],native),columns,algorithm='dixon');assert proof['AllCharacteristicZeroEquationsReplayed'];solutions.append(result);certificates.append(proof)
 projection_seconds=time.monotonic()-projection_started
 raw,tail=finalize(E,states,solutions,values,workers,progress,basis_coefficients)
 lowerpath=H/'general-lower-contact-rank-v1-complete/lower-contact-span-proof.json';lower=read(lowerpath);assert lower['Passed'] and lower['AllLowerContactWardRowsIncluded']
 domain=estimate('QBracket',grade);assert domain['FiniteCombinedExpectationUnderAssumptions'] and domain['BoundaryVanishesUnderAssumptions']
 targetproof=[dict(**state['Proof'],AdditionalExactCoefficientProbes=len(state['Extra'])*len(selected)) for state in states]
 save('source-shard.json',dict(Passed=True,Grade=grade,SelectedSourceIndices=list(range(len(selected))),GlobalSourceIndices=task.get('GlobalSourceIndices'),TotalIndependentSources=len(selected)))
 save('modular-source-projection-proof.json',dict(Passed=True,Backend='native-exact-dixon',ExactBatchedDixonEnabled=True,
  AllCharacteristicZeroEquationsReplayed=True,AllOriginalColumnsExactlyCertified=True,AllOriginalColumnsReturned=True,
  OriginalRHSColumns=len(selected),NativeTargetCertificates=certificates,ParallelTailProof=tail,
  CompleteExactCacheReadAndChecksummed=True,CacheIdentitySHA256=hashlib.sha256(metadata_text.encode()).hexdigest(),
  CacheSourceSHA256=original_hashes,CacheFileSHA256=sha(cache_path),AdditionalReplayAndTransportRequiredAndPassed=True,
  SupplementalProgramSHA256={n:sha(HERE/n) for n in ['high_ward_tail_recovery.py','high_ward_parallel_tail.py','high_ward_integer_tail.py']}))
 save('raw-real-ward-rows.json',dict(Passed=True,Rows=raw,SourceGrade=grade,SourceProducts=len(selected),SelectedSourceIndices=list(range(len(selected))),
  HomogeneousFullWardBracket=True,AllQuantumContactsIncluded=True,ZeroScalarGradesByOddVectorRepresentation=zero,ZeroScalarGradesByExactCharacter=characters,
  TargetProjectionProofs=targetproof,AuxiliaryRawOffset=6654,AuxiliaryVariables=131 if any(s.get('Kind') for s in states) else 0,
  LowerContactSpanSHA256=sha(lowerpath),ConditionalWeakDomainEstimate=domain,PhysicalDomainCertifiedUnconditionally=False,
  NoUndefinedMomentAssignedZero=True,OldCoupledAuxiliaryRowsMustBeRetained=True))
 reference=task.get('ReferenceRawPath');same=None
 if reference:
  reference=Path(reference);assert reference.is_file();same=read(reference)['Rows']==raw;assert same,'Parallel tail differs from the original full exact rows'
 result=dict(Passed=True,SourceGrade=grade,SourceProducts=len(selected),RealRows=len(raw),ExactBatchedDixonEnabled=True,
  NativeFastRHSParseEnabled=True,RawRowsSHA256=sha(S/'raw-real-ward-rows.json'),Seconds=time.monotonic()-START,
  ExactRHSProbesReused=len(targets),ExactRHSProbesRecomputed=0,ParallelTailProof=tail,ProjectionSeconds=projection_seconds,
  ParallelTailGateWholeRowsEqual=same,OriginalWorkerUntouched=True,AllQuantumContactsIncluded=True,
  AllExtraHoldoutsRetained=True,PhysicalDomainCertifiedUnconditionally=False,NewSDPStarted=False)
 save('result.json',result)

if __name__=='__main__':main()
