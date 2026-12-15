"""Project a complete scalar-row boundary channel using cached moment minors."""
import hashlib,json,multiprocessing,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic();ENGINE=None;FUNCTION=None
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def evaluate(mon):return mon,[ENGINE.Q.serial(q) for q in FUNCTION.coefficient(mon)]

def modular_sources():
 names=['high_ward_modular_left.py','high_ward_crt_projection.py','high_ward_modular_boundary_batch.py','high_ward_singlet_boundary_project.py']
 return {name:sha(HERE/name) for name in names}

def modular_backend_allowed(cfg,left,right):
 if cfg and cfg.get('ModularBackendValidation'):
  assert left['ID']==cfg['LeftSector'] and right['ID']==cfg['RightSector']
  assert cfg['KernelTag']=='9c005ba24d8589c3f680','Validation must replay the frozen first complete channel'
  return True
 p=H/'modular-left-gate-result-v1.json'
 if not p.is_file():return False
 gate=read(p)
 return bool(gate.get('Passed') and gate.get('SourceSHA256')==modular_sources())

def direct_gate(states):
 E=ENGINE;Q=E.Q;W=E.W;left=FUNCTION.left;right=FUNCTION.right;checks=[]
 from high_ward_short_star_index import canonical_regression
 regression=canonical_regression(W,Q)
 for wanted in [2,0]:
  chosen=None
  for state in states:
   if state['Grade'][2]!=wanted:continue
   for mon in state['Probes']:
    for li,ri,alpha,c in FUNCTION.coupling:
     values=FUNCTION.coefficient_term(mon,li,ri,alpha)
     if any(any(q) for q in values):chosen=mon,li,ri,alpha,values;break
    if chosen:break
   if chosen:break
  assert chosen,('A nonzero component comparison is required',wanted)
  mon,li,ri,alpha,values=chosen;i=next(i for i,q in enumerate(values) if any(q));lr,rr=divmod(i,right['ExpectedRows'])
  image=E.actions[alpha].apply(W.dagger(E.sym.component(left['ID'],lr,0,li)))
  def expanded(lm):return [image.get(lm,Q.ZERO) if j==lr else Q.ZERO for j in range(left['ExpectedRows'])]
  actual=FUNCTION.coefficient_term(mon,li,ri,alpha,left_provider=expanded)
  assert actual[i]==values[i],'Expanded canonical row action differs from reverse functional action'
  checks.append(dict(Monomial=list(map(list,mon)),SourceRow=i,ExactValue=Q.serial(actual[i]),Fermions=wanted))
 save('direct-clifford-gate.json',dict(Passed=True,Checks=checks,FullStarProductRegressionMonomials=regression,ExpandedCanonicalRowActionsReplayed=True))

def main():
 global ENGINE,FUNCTION
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_singlet_boundary_coefficients import SingletBoundaryCoefficients
 from high_ward_cached_projection import prepare_grade
 from high_ward_q4_linear import solve_columns
 from high_ward_gram_scope import gram_bracket_grades
 from flint import ctx
 assert read(H/'boundary-generation-audit-result-v1.json')['Passed']
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 ENGINE=GramTransport(k,W,CoefficientOracle(k,W),progress,cache_directory=S/'action-cache');E=ENGINE;Q=E.Q
 cfg=read(HERE/'boundary-projection-task.json') if (HERE/'boundary-projection-task.json').is_file() else None
 if cfg:
  left=E.by_id[cfg['LeftSector']];right=E.by_id[cfg['RightSector']]
  assert left['Grade']==[1,2,0] and right['Grade']==[1,1,1] and left['Color']==right['Color']==[0,0]
 else:left=E.sector([1,2,0],[0,0],[1,0,0,0]);right=E.sector([1,1,1],[0,0],[0,0,0,1])
 FUNCTION=SingletBoundaryCoefficients(E,left,right)
 bucket_gate=H/'weight-bucket-gate-result-v1.json'
 if not (bucket_gate.is_file() and read(bucket_gate).get('Passed')):
  # Production keeps the original ordering until the frozen full-model
  # comparison has passed. Benchmark workers call the new method directly.
  FUNCTION.coefficient=FUNCTION.coefficient_reference
 states=[];zero_scalar=[]
 for grade in [[1,3,2],[3,2,2],[1,3,0],[0,2,2],[0,2,0],[3,2,0],[2,1,2],[2,1,0],[1,0,2]]:
  if grade[2]==0 and (grade[0]+grade[1])%2 and grade[0]+grade[1]<9:
   zero_scalar.append(grade);continue
  progress('loading-proved-left-moment-minor-and-chart',Grade=grade);states.append(prepare_grade(E,grade,H))
 # An odd tensor power below nine of the Spin(9) vector has no scalar.
 # These grades vanish after the full exact intertwiner contraction;
 # their absence is not a zero assignment to an unknown moment.
 import random
 rng=random.Random(231902);zero_probes=[];bar=W.B.action()['x']['bar']
 fixed=[i for i in range(72) if not any(E.oracle.weight(((i,),(),())))];assert fixed
 for grade in zero_scalar+[[1,0,0]]:
  for repeat in range(8):
   x=rng.choice(fixed);a=rng.randrange(72);b=rng.randrange(72)
   if grade==[3,2,0]:mon=(tuple(sorted((x,a,bar[a]))),tuple(sorted((b,bar[b]))),())
   elif grade==[2,1,0]:mon=(tuple(sorted((a,bar[a]))),(x,),())
   else:mon=((x,),(),())
   zero_probes.append(mon)
 zero_probes=list(dict.fromkeys(zero_probes));zero_checks=[]
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for mon,values in pool.imap_unordered(evaluate,zero_probes,chunksize=1):
   assert all(not any(Q.parse(q)) for q in values),'A representation-forbidden scalar contact did not cancel'
   zero_checks.append(list(map(list,mon)))
   progress('checking-zero-scalar-contact-grades',Completed=len(zero_checks),Total=len(zero_probes),Workers=workers)
 save('zero-scalar-grade-proof.json',dict(Passed=True,Grades=zero_scalar+[[1,0,0]],
     Reason='odd Spin(9) vector tensor power below rank nine has no invariant',
     ExactCoefficientChecks=len(zero_checks),NoUnknownMomentSetToZero=True,Probes=zero_checks))
 direct_gate(states)
 targets=list(dict.fromkeys(m for s in states for m in s['Probes']+s['Extra']));workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
 values={};modular_solutions=None;modular_proof=None
 if modular_backend_allowed(cfg,left,right):
  from high_ward_modular_boundary_batch import project as modular_project
  known={}
  if cfg and cfg.get('ModularBackendValidation'):
   frozen=H/'general-singlet-boundary-project-v3-complete/coefficient-functionals.json';data=read(frozen);assert data['Passed']
   known={tuple(map(tuple,m)):[Q.parse(q) for q in v] for m,v in data['Values']}
  values,modular_solutions,modular_proof=modular_project(FUNCTION,states,workers,progress,known)
  save('modular-left-projection-proof.json',dict(**modular_proof,SourceSHA256=modular_sources()))
 else:
  with multiprocessing.get_context('fork').Pool(workers) as pool:
   for mon,v in pool.imap_unordered(evaluate,targets,chunksize=1):
    values[mon]=[Q.parse(q) for q in v];progress('factorized-left-boundary-coefficient-probes',Completed=len(values),Total=len(targets),Workers=workers)
 save('coefficient-functionals.json',dict(Passed=True,Values=[[list(map(list,m)),[Q.serial(q) for q in v]] for m,v in values.items()]))
 coordinates=[{} for _ in range(left['ExpectedRows']*right['ExpectedRows'])];proofs=[]
 try:ctx.threads=workers
 except (AttributeError,TypeError):pass
 for state_index,state in enumerate(states):
  m=state['Dimension'];progress('exact-left-moment-coordinate-solve',Grade=state['Grade'],Dimension=m)
  rhs=[[values[mon][i] for mon in state['Probes']] for i in range(len(coordinates))]
  if modular_solutions is None:solutions,proof=solve_columns(state['Matrix'],rhs,Q)
  else:
   solutions=modular_solutions[state_index]
   proof=dict(Passed=True,Backend='four-split-modular-CRT',BatchProofSHA256=sha(S/'modular-left-projection-proof.json'),AllCharacteristicZeroEquationsReplayed=True)
  for mon in state['Extra']:
   basis=[E.oracle.leading_entry(*op,mon) for op in state['Operators']]
   for i,solution in enumerate(solutions):
    predicted=Q.ZERO
    for a,b in zip(solution,basis):predicted=Q.add(predicted,Q.mul(a,b))
    assert predicted==values[mon][i],'Independent left boundary coefficient holdout'
  for i,solution in enumerate(solutions):
   for j in range(m):
    value=Q.ZERO
    for a,row in zip(solution,state['Chart']):
     if any(a) and any(row[j]):value=Q.add(value,Q.mul(a,row[j]))
    if any(value):coordinates[i][state['Offset']+j]=value
  proofs.append(dict(**state['Proof'],ExactSolve=proof,AdditionalExactHoldouts=len(state['Extra'])*len(coordinates)))
 tag=hashlib.sha256((left['ID']+right['ID']).encode()).hexdigest()[:20]
 path=next(H/('general-stageB-s'+str(i).zfill(2)+'-v3-complete/pairs/'+tag+'/factorized-ward-kernel.json') for i in range(1,9) if (H/('general-stageB-s'+str(i).zfill(2)+'-v3-complete/pairs/'+tag+'/factorized-ward-kernel.json')).is_file())
 kernel=read(path);assert kernel['Passed'] and kernel['ReusedAvailableExactCG'];component=kernel['Components'][0];rows=component['RightGramRows']
 for i,out in enumerate(coordinates):
  for part in [0,2]:
   for j,q in rows[2*i+part//2]:
    value=Q.parse((q+['0','0']) if part==0 else (['0','0']+q));z=Q.add(out.get(j,Q.ZERO),value)
    if any(z):out[j]=z
    else:out.pop(j,None)
 chart=read(R/'full-generation-20261130/contact-repair-v2/assembled-gram-ward-index.json')
 grades={c['CoordinateOffset']+i:tuple(c['Grade']) for c in chart['Cases'] for i in range(c['RealMoments'])}
 allowed=gram_bracket_grades(left['Grade'],right['Grade'])
 assert all(grades[j] in allowed for row in coordinates for j in row),'Lower contacts must cancel after the two complete Ward halves are combined'
 real=E.real_rows(coordinates)
 save('raw-real-ward-rows.json',dict(Passed=True,Rows=real,SourceGrade=[2,3,1],Channels=1,SourceProducts=len(coordinates),
    LeftProjectionProofs=proofs,RightKernelPath=str(path),RightKernelSHA256=sha(path),
    AllQuantumContactsIncluded=True,LowerHalfContactsCancelledExactly=True,NoAuxiliaryMomentSetToZero=True))
 if cfg and cfg.get('DeferIncrementalRank'):
  save('result.json',dict(Passed=True,SourceGrade=[2,3,1],KernelTag=tag,SourceProducts=len(coordinates),
     RealRows=len(real),LeftSector=left['ID'],RightSector=right['ID'],
     LeftInvariantCoordinateProjectionPassed=True,LowerQuantumContactCancellationPassed=True,
     RawRowsSHA256=sha(S/'raw-real-ward-rows.json'),IncrementalRankDeferredToSharedBatch=True,
     OldEqualitiesNotReeliminated=True,PhysicalDomainAndCommonKernelAuditPending=True,
     LeftProjectionBackend='four-split-modular-CRT' if modular_proof else 'exact-rational',ModularProofSHA256=sha(S/'modular-left-projection-proof.json') if modular_proof else None,
     NewSDPStarted=False,Seconds=time.monotonic()-START))
  return
 rank=None
 progress('restricting-complete-projected-boundary-rows',Rows=len(real))
 import ward_auxiliary as A
 from high_ward_native_q2 import activate
 native=activate(A);save('native-field-regression.json',native)
 from high_ward_project_p4 import certify_increment
 try:rank=certify_increment(real)
 except AssertionError as error:
  if 'hidden Gram-null direction' not in str(error):raise
  rank=dict(Passed=False,JointHiddenGramNullEliminationRequired=True,Message=str(error))
 if rank['Passed']:
  from fractions import Fraction
  from high_ward_q2_rref import exact_rref
  base=read(H/'general-stageA-rank-join-v1-complete/incremental-affine-equalities.json')
  pivots=sorted(({j:A.parse(q) for j,q in row} for row in base['Rows']),key=min)
  prior_rank=2570
  if cfg:
   oldroot=H/'general-boundary-rank-native-v1-complete';old=read(oldroot/'result.json')
   assert old['Passed'] and old['JointRank']['AugmentedFiniteOuterExactRank']==cfg['ReuseVerifiedBoundaryRank']==2582
   oldproof=read(oldroot/'incremental-rank-proof.json');assert oldproof['Passed'] and oldproof['AdditionalRank']==12
   extra=[{j:A.parse(q) for j,q in row} for row in oldproof['Rows']];assert len(extra)==12
   old_pivots={min(row) for row in pivots}
   assert all(not old_pivots.intersection(row) for row in extra)
   pivots=sorted(pivots+extra,key=min);assert len({min(row) for row in pivots})==len(pivots)
   prior_rank=2582
  reduced=[]
  for index,raw in enumerate(rank['RestrictedNewRows']):
   row={j:A.parse(q) for j,q in raw}
   for old in pivots:
    p=min(old);factor=row.get(p,A.ZERO)
    if factor!=A.ZERO:A.axpy(row,old,(-factor[0],-factor[1]))
   reduced.append({j:tuple(Fraction(str(x)) for x in q) for j,q in row.items()})
   progress('reducing-against-completed-boundary-and-stageA-basis',Completed=index+1,Total=len(real),PriorRank=prior_rank)
  additional,proof=exact_rref(reduced,threads=workers)
  save('incremental-rank-proof.json',dict(Passed=True,Restriction=rank,PriorRank=prior_rank,AdditionalRank=len(additional),Proof=proof,
      Rows=[[[j,[str(x) for x in q]] for j,q in sorted(row.items())] for row in additional]))
  rank_summary=dict(Passed=True,PriorRank=prior_rank,AdditionalRank=len(additional),AugmentedFiniteOuterExactRank=prior_rank+len(additional))
 else:rank_summary=rank
 save('result.json',dict(Passed=True,SourceGrade=[2,3,1],CompleteColorSingletBoundaryChannel=True,SourceProducts=len(coordinates),
    RealRows=len(real),LeftSector=left['ID'],RightSector=right['ID'],LeftInvariantCoordinateProjectionPassed=True,LowerQuantumContactCancellationPassed=True,
    JointRank=rank_summary,AllOtherBoundaryChannelsStillRequireProjection=True,
    PhysicalDomainAndCommonKernelAuditPending=True,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
