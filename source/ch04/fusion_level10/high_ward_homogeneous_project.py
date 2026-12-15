"""Project a source-sector shard jointly across all its selected channels."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(n,d):
 p=S/n;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def source_backend_hashes():
 return {name:sha(HERE/name) for name in ['high_ward_homogeneous_source.py','high_ward_auxiliary_projection_state.py','high_ward_homogeneous_project.py','high_ward_source_oracle.py',
  'high_ward_sparse_chart.py','high_ward_screened_projection.py','high_ward_screened_boundary_batch.py','high_ward_screened_native_gate.py','high_ward_cached_projection.py',
  'high_ward_modular_left.py','high_ward_crt_projection.py','high_ward_modular_boundary_batch.py','high_ward_zero_scalar.py','high_ward_selected_rows.py','high_ward_probe_lookup.py','high_ward_exact_rhs_cache.py','high_ward_native_q4.py','high_ward_typed_symbols.py','high_ward_single_prime.py','high_ward_modular_rhs_cache.py','high_ward_gauged_exact.py','high_ward_exact_dixon_batch.py','high_ward_integer_q4.py']}
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_homogeneous_source import HomogeneousSourceWard
 from high_ward_modular_boundary_batch import project
 from high_ward_cached_projection import prepare_grade
 from high_ward_auxiliary_projection_state import prepare as prepare_aux,basis_coefficients
 from high_ward_gram_scope import action_grades
 from high_ward_weak_domain import estimate
 from high_ward_sparse_chart import compile_chart,transport
 from high_ward_zero_scalar import certified_zero_scalar_grade
 cfg=read(HERE/'general-task.json');grade=cfg['Grade'];basispath=H/cfg['SelectionPath'];basis=read(basispath)
 assert basis['Passed'] and basis['Grade']==grade
 backend=cfg.get('ProjectionBackend','four-split-modular-CRT')
 assert backend in ['four-split-modular-CRT','screened-four-split-modular-CRT','native-exact-dixon']
 if backend=='screened-four-split-modular-CRT':
  from high_ward_screened_boundary_batch import project
 if backend=='native-exact-dixon':
  from high_ward_exact_dixon_batch import project
 if cfg.get('WholeSourceValidation'):assert grade==[2,3,1] and len(basis['SelectedSources'])==12
 else:
  registry=cfg.get('GateRegistry','homogeneous-source-gate-result-v1.json');assert registry in ['homogeneous-source-gate-result-v1.json','homogeneous-source-gate-result-v2.json','homogeneous-source-gate-result-v3.json','homogeneous-source-gate-result-v4.json','homogeneous-source-gate-result-v5.json','homogeneous-source-gate-result-v6.json','homogeneous-source-gate-result-v7.json','homogeneous-source-gate-result-v8.json','single-prime-source-gate-result-v1.json','native-dixon-source-gate-result-v1.json','optimized-dixon-source-gate-result-v1.json','unrestricted-optimized-dixon-source-gate-result-v1.json']
  validation=read(H/registry);assert validation['Passed'] and validation['SourceSHA256']==source_backend_hashes()
  if cfg.get('OnePrimeScout'):
   assert registry=='single-prime-source-gate-result-v1.json' and validation['Result']['All24ExactReferenceRowsMatchModuloPrime']
   assert cfg['ScoutPrime']==validation['Result']['Prime']
  else:
   assert registry!='single-prime-source-gate-result-v1.json'
   if backend=='screened-four-split-modular-CRT':assert validation['Result'].get('RHSScreeningEnabled')
   if backend=='native-exact-dixon':
    assert registry in ['native-dixon-source-gate-result-v1.json','optimized-dixon-source-gate-result-v1.json','unrestricted-optimized-dixon-source-gate-result-v1.json'] and validation['Result']['ExactBatchedDixonEnabled'] and validation['Result']['All24OriginalProductSourceContactResidualsReplayed']
    if registry in ['optimized-dixon-source-gate-result-v1.json','unrestricted-optimized-dixon-source-gate-result-v1.json']:assert validation['Result']['NativeFastRHSParseEnabled']
   else:assert registry not in ['native-dixon-source-gate-result-v1.json','optimized-dixon-source-gate-result-v1.json','unrestricted-optimized-dixon-source-gate-result-v1.json']
 lowerpath=H/'general-lower-contact-rank-v1-complete/lower-contact-span-proof.json';lower=read(lowerpath)
 assert lower['Passed'] and lower['AllLowerContactWardRowsIncluded'] and lower['AllRowsExactlyReplayed']
 gate=read(H/'modular-left-gate-result-v1.json');assert gate['Passed'] and gate['Result']['ExactOriginalProjectionEquationsReplayed']
 allsources=basis['SelectedSources'];selected=[s for i,s in enumerate(allsources) if i%cfg['Shards']==cfg['Index']];assert selected
 save('source-shard.json',dict(Passed=True,Grade=grade,Shard=cfg,SelectedSourceIndices=[i for i in range(len(allsources)) if i%cfg['Shards']==cfg['Index']],
   SelectedSources=len(selected),TotalIndependentSources=len(allsources),SelectionSHA256=sha(basispath),LowerContactSpanSHA256=sha(lowerpath)))
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W),progress,cache_directory=S/'action-cache');Q=E.Q;function=HomogeneousSourceWard(E,selected,grade,probe_lookup=cfg.get('ProbeLookupEnabled',False),typed_coefficients=cfg.get('TypedFrozenCoefficients',False));states=[];zero=[];zero_character=[]
 for target in sorted(action_grades(grade,third=True)):
  if target[2]==0 and sum(target[:2])%2 and sum(target[:2])<9:zero.append(list(target));continue
  character=certified_zero_scalar_grade(E.root,target)
  if character is not None:zero_character.append(character);continue
  progress('loading-complete-target-coordinate-minors',Grade=list(target))
  states.append(prepare_aux(E,H) if target==(1,0,6) else prepare_grade(E,target,H))
 workers=max(1,int(os.environ.get('SLURM_CPUS_PER_TASK','1')))
 if cfg.get('OnePrimeScout'):
  from high_ward_single_prime import project as scout
  assert not cfg.get('ExactRHSReuse') and function.probe_lookup and function.typed_coefficients
  raw,proof=scout(function,states,workers,progress,int(cfg['ScoutPrime']),source_backend_hashes())
  domain=estimate('QBracket',grade)
  assert domain['FiniteCombinedExpectationUnderAssumptions'] and domain['BoundaryVanishesUnderAssumptions']
  save('single-prime-projection-proof.json',proof)
  save('raw-modular-ward-rows.json',dict(Passed=True,Rows=raw,Prime=proof['Prime'],SourceGrade=grade,SourceProducts=len(selected),
   SelectedSourceIndices=[i for i in range(len(allsources)) if i%cfg['Shards']==cfg['Index']],
   HomogeneousFullWardBracket=True,AllQuantumContactsIncluded=True,AuxiliaryRawOffset=6654,
   AuxiliaryVariables=131 if any(s.get('Kind') for s in states) else 0,LowerContactSpanSHA256=sha(lowerpath),
   ZeroScalarGradesByOddVectorRepresentation=zero,ZeroScalarGradesByExactCharacter=zero_character,
   TargetProjectionProofs=[s['Proof'] for s in states],ConditionalWeakDomainEstimate=domain,
   PhysicalDomainCertifiedUnconditionally=False,NoUndefinedMomentAssignedZero=True,
   ModularScoutOnly=True,ExactEquationsCertified=False,FinalSDPInput=False))
  save('result.json',dict(Passed=True,SourceGrade=grade,SourceProducts=len(selected),RealRows=len(raw),
   Prime=proof['Prime'],ModularScoutOnly=True,AllQuantumContactsIncluded=True,ExactEquationsCertified=False,
   FinalSDPInput=False,AdaptiveCRTUsed=False,ExactRHSProviderCalled=False,TypedFrozenCoefficients=True,
   RawModularRowsSHA256=sha(S/'raw-modular-ward-rows.json'),SourceSHA256=source_backend_hashes(),
   Seconds=time.monotonic()-START))
  return
 reuse=cfg.get('ExactRHSReuse',False)
 if reuse:function.rhs_cache_source_identity=source_backend_hashes()
 assert not reuse or backend in ['screened-four-split-modular-CRT','native-exact-dixon']
 values,solutions,proof=project(function,states,workers,progress,**({'exact_rhs_reuse':True} if reuse else {}))
 save('modular-source-projection-proof.json',dict(**proof,SourceGrade=grade,LowerContactSpanSHA256=sha(lowerpath),SourceSelectionSHA256=sha(basispath),
  HomogeneousSourceWardUsed=True,FullGrade19ProductSourceEquivalenceRequiresIncludedLowerWardBasis=True))
 coordinates=[{} for s in selected];targetproof=[]
 for state,columns in zip(states,solutions):
  for mon in state['Extra']:
   row=basis_coefficients(state,E,mon)
   for i,column in enumerate(columns):
    value=Q.ZERO
    for a,b in zip(row,column):value=Q.add(value,Q.mul(a,b))
    assert value==values[mon][i],'Independent exact homogeneous-source Ward coefficient replay failed'
  sparse=compile_chart(state['Chart'],state['Dimension'])
  for i,column in enumerate(transport(columns,sparse,Q)):
   for j,value in column.items():coordinates[i][state['Offset']+j]=value
  targetproof.append(dict(**state['Proof'],AdditionalExactCoefficientProbes=len(state['Extra'])*len(selected)))
 raw=E.real_rows(coordinates);domain=estimate('QBracket',grade)
 assert domain['FiniteCombinedExpectationUnderAssumptions'] and domain['BoundaryVanishesUnderAssumptions']
 save('raw-real-ward-rows.json',dict(Passed=True,Rows=raw,SourceGrade=grade,SourceProducts=len(selected),SelectedSourceIndices=[i for i in range(len(allsources)) if i%cfg['Shards']==cfg['Index']],
  HomogeneousFullWardBracket=True,AllQuantumContactsIncluded=True,ZeroScalarGradesByOddVectorRepresentation=zero,ZeroScalarGradesByExactCharacter=zero_character,
  TargetProjectionProofs=targetproof,AuxiliaryRawOffset=6654,AuxiliaryVariables=131 if any(s.get('Kind') for s in states) else 0,
  LowerContactSpanSHA256=sha(lowerpath),ConditionalWeakDomainEstimate=domain,PhysicalDomainCertifiedUnconditionally=False,
  NoUndefinedMomentAssignedZero=True,OldCoupledAuxiliaryRowsMustBeRetained=True))
 save('result.json',dict(Passed=True,SourceGrade=grade,SourceProducts=len(selected),RealRows=len(raw),AcrossChannelBatching=True,
  SourceChannels=len(function.channels),TargetGrades=[s['Grade'] for s in states],Backend=backend,
  RHSScreeningEnabled=backend=='screened-four-split-modular-CRT',SparseCoordinateTransport=True,
  ExactBatchedDixonEnabled=backend=='native-exact-dixon',
  NativeFastRHSParseEnabled=proof.get('ExactRHSReuse',{}).get('NativeArithmeticProof',{}).get('FastNativeParsingEnabled',False),
  OriginalRHSColumns=proof.get('OriginalRHSColumns'),CRTColumnsPerTarget=proof.get('CRTColumnsPerTarget'),
  ExactAllColumnSpanCertified=proof.get('ExactAllColumnSpanCertified'),ScreenFallbackReason=proof.get('ScreenFallbackReason'),
  RawRowsSHA256=sha(S/'raw-real-ward-rows.json'),AuxiliaryEliminationPending=any(s.get('Kind') for s in states),
  FullLevel19EquationsGenerated=False,NewSDPStarted=False,ProbeLookupEnabled=function.probe_lookup,TypedFrozenCoefficients=function.typed_coefficients,ExactRHSReuseEnabled=reuse,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
