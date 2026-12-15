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

def direct_gate(states):
 E=ENGINE;Q=E.Q;W=E.W;left=FUNCTION.left;right=FUNCTION.right;checks=[]
 for wanted in [4,2]:
  chosen=None
  for state in states:
   if state['Grade'][2]!=wanted:continue
   for mon in state['Probes']:
    values=FUNCTION.coefficient(mon)
    if any(any(q) for q in values):chosen=mon,values;break
   if chosen:break
  assert chosen,('The direct boundary comparison must include a nonzero coefficient',wanted)
  mon,values=chosen;i=next(i for i,q in enumerate(values) if any(q));li,ri=divmod(i,right['ExpectedRows'])
  a=W.dagger(E.sym.component(left['ID'],li,0,0));total=Q.ZERO
  for component,alpha,c in FUNCTION.coupling:
   image=E.actions[alpha].apply(a)
   selected={m:q for m,q in image.items() if m[0]==mon[0] and m[1]==mon[1]}
   if not selected:continue
   b=E.sym.component(right['ID'],ri,0,component)
   value=W.product(selected,b).get(mon,Q.ZERO);total=Q.add(total,Q.mul(c,value))
  assert total==values[i],'Factorized boundary coefficient differs from direct row action and canonical star product'
  checks.append(dict(Monomial=list(map(list,mon)),SourceRow=i,ExactValue=Q.serial(total),Fermions=wanted))
 save('direct-clifford-gate.json',dict(Passed=True,Checks=checks,NoContactAndOneContactCompared=True))

def main():
 global ENGINE,FUNCTION
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_scalar_boundary_coefficients import ScalarBoundaryCoefficients
 from high_ward_cached_projection import prepare_grade
 from high_ward_q4_linear import solve_columns
 from high_ward_gram_scope import gram_bracket_grades
 from flint import ctx
 assert read(H/'boundary-generation-audit-result-v1.json')['Passed']
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 ENGINE=GramTransport(k,W,CoefficientOracle(k,W),progress,cache_directory=S/'action-cache');E=ENGINE;Q=E.Q
 left=E.sector([3,1,0],[0,0],[0,0,0,0]);right=E.sector([0,0,3],[0,0],[0,0,0,1]);FUNCTION=ScalarBoundaryCoefficients(E,left,right)
 states=[]
 for grade in [[2,1,4],[4,0,4],[2,1,2],[4,0,2]]:
  progress('loading-proved-left-moment-minor-and-chart',Grade=grade);states.append(prepare_grade(E,grade,H))
 direct_gate(states)
 targets=list(dict.fromkeys(m for s in states for m in s['Probes']+s['Extra']));workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
 values={};modular_solutions=None;modular_proof=None
 from high_ward_singlet_boundary_project import modular_backend_allowed
 if modular_backend_allowed(None,left,right):
  from high_ward_modular_boundary_batch import project as modular_project
  values,modular_solutions,modular_proof=modular_project(FUNCTION,states,workers,progress)
  save('modular-left-projection-proof.json',dict(**modular_proof,ScalarSourceSHA256=sha(HERE/'high_ward_scalar_boundary_coefficients.py')))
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
   solutions=modular_solutions[state_index];proof=dict(Passed=True,Backend='four-split-modular-CRT',BatchProofSHA256=sha(S/'modular-left-projection-proof.json'),AllCharacteristicZeroEquationsReplayed=True)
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
 save('raw-real-ward-rows.json',dict(Passed=True,Rows=real,SourceGrade=[3,1,3],Channels=1,SourceProducts=len(coordinates),
    LeftProjectionProofs=proofs,RightKernelPath=str(path),RightKernelSHA256=sha(path),
    AllQuantumContactsIncluded=True,LowerHalfContactsCancelledExactly=True,NoAuxiliaryMomentSetToZero=True))
 rank=None
 from high_ward_project_p4 import certify_increment
 try:rank=certify_increment(real)
 except AssertionError as error:
  if 'hidden Gram-null direction' not in str(error):raise
  rank=dict(Passed=False,JointHiddenGramNullEliminationRequired=True,Message=str(error))
 if rank['Passed']:
  import ward_auxiliary as A
  from high_ward_q2_rref import exact_rref
  base=read(H/'general-stageA-rank-join-v1-complete/incremental-affine-equalities.json')
  pivots=sorted(({j:A.parse(q) for j,q in row} for row in base['Rows']),key=min)
  reduced=[]
  for raw in rank['RestrictedNewRows']:
   row={j:A.parse(q) for j,q in raw}
   for old in pivots:
    p=min(old);factor=row.get(p,A.ZERO)
    if factor!=A.ZERO:A.axpy(row,old,(-factor[0],-factor[1]))
   reduced.append(row)
  additional,proof=exact_rref(reduced,threads=workers)
  save('incremental-rank-proof.json',dict(Passed=True,Restriction=rank,PriorRank=2570,AdditionalRank=len(additional),Proof=proof))
  rank_summary=dict(Passed=True,PriorRank=2570,AdditionalRank=len(additional),AugmentedFiniteOuterExactRank=2570+len(additional))
 else:rank_summary=rank
 save('result.json',dict(Passed=True,SourceGrade=[3,1,3],CompleteScalarBoundaryChannel=True,SourceProducts=len(coordinates),
    RealRows=len(real),LeftInvariantCoordinateProjectionPassed=True,LowerQuantumContactCancellationPassed=True,
    JointRank=rank_summary,AllOtherBoundaryChannelsStillRequireProjection=True,
    PhysicalDomainAndCommonKernelAuditPending=True,LeftProjectionBackend='four-split-modular-CRT' if modular_proof else 'exact-rational',NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
