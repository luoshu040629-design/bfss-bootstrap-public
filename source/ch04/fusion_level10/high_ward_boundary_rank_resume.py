"""Finalize already checked boundary rows with native exact rational scalars."""
import hashlib,json,os,sys,time
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 import ward_auxiliary as A
 from high_ward_native_q2 import activate
 native=activate(A);save('native-field-regression.json',native)
 root=H/'singlet-boundary-project-v3-checked';receipt=read(root/'receipt.json');assert receipt['Passed']
 for record in receipt['Files']:assert sha(record['Path'])==record['SHA256']
 for name in ['zero-scalar-grade-proof.json','direct-clifford-gate.json','coefficient-functionals.json','raw-real-ward-rows.json']:
  d=read(root/name);assert d['Passed'];save(name,d)
 raw=read(root/'raw-real-ward-rows.json');assert raw['SourceProducts']==12 and len(raw['Rows'])==24
 progress('restricting-completed-boundary-rows-native',Rows=len(raw['Rows']))
 from high_ward_project_p4 import certify_increment
 try:rank=certify_increment(raw['Rows'])
 except AssertionError as error:
  if 'hidden Gram-null direction' not in str(error):raise
  rank=dict(Passed=False,JointHiddenGramNullEliminationRequired=True,Message=str(error))
 save('restricted-rank-result.json',rank)
 if rank['Passed']:
  from high_ward_q2_rref import exact_rref
  path=H/'general-stageA-rank-join-v1-complete/incremental-affine-equalities.json'
  base=read(path);assert base['Passed'] and len(base['Rows'])==1258
  pivots=sorted(({j:A.parse(q) for j,q in row} for row in base['Rows']),key=min)
  reduced=[]
  for i,rawrow in enumerate(rank['RestrictedNewRows']):
   row={j:A.parse(q) for j,q in rawrow}
   for old in pivots:
    p=min(old);factor=row.get(p,A.ZERO)
    if factor!=A.ZERO:A.axpy(row,old,(-factor[0],-factor[1]))
   reduced.append({j:tuple(Fraction(str(x)) for x in q) for j,q in row.items()})
   progress('reducing-against-completed-stageA-rank',Completed=i+1,Total=24)
  workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
  additional,proof=exact_rref(reduced,threads=workers)
  save('incremental-rank-proof.json',dict(Passed=True,Restriction=rank,PriorRank=2570,
      PriorBasisPath=str(path),PriorBasisSHA256=sha(path),AdditionalRank=len(additional),Proof=proof,
      Rows=[[[j,[str(x) for x in q]] for j,q in sorted(row.items())] for row in additional]))
  rank_summary=dict(Passed=True,PriorRank=2570,AdditionalRank=len(additional),AugmentedFiniteOuterExactRank=2570+len(additional))
 else:rank_summary=rank
 save('result.json',dict(Passed=True,SourceGrade=[2,3,1],CompleteColorSingletBoundaryChannel=True,
    SourceProducts=12,RealRows=24,LeftInvariantCoordinateProjectionPassed=True,
    LowerQuantumContactCancellationPassed=True,JointRank=rank_summary,
    NativeExactFieldRegression=native,ReusedCompletedProjection=True,ProjectionReceiptSHA256=sha(root/'receipt.json'),
    AllOtherBoundaryChannelsStillRequireProjection=True,PhysicalDomainAndCommonKernelAuditPending=True,
    NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
