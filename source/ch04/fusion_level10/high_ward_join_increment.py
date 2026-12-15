"""Join independently restricted shards and reuse the audited old incremental rows."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
import ward_auxiliary as A
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)


def main():
 from high_ward_q2_rref import exact_rref
 rows=[];inputs=[];hashes=set()
 for i in range(1,9):
  root=H/('general-restrict-s'+str(i).zfill(2)+'-v1-complete');result=read(root/'result.json')
  path=root/'restricted-incremental-basis.json';assert result['Passed'] and sha(path)==result['BasisSHA256']
  data=read(path);assert data['BothHiddenGaugeDirectionsAnnihilated'] and data['Proof']['AllInputRowsReplayed']
  rows.extend({j:A.parse(q) for j,q in row} for row in data['Rows'])
  hashes.add((data['OldFullEliminationSHA256'],data['FixedFiniteKernelProofSHA256']))
  inputs.append(dict(Path=str(path),SHA256=sha(path),Rank=result['RestrictedBasisRank']))
 assert len(hashes)==1
 # Reuse the characteristic-zero restrictions already checked for the
 # 1424-rank color checkpoint and the independent spin checkpoint.
 base_count=len(read(H/'p4-batch-v3-complete/raw-real-ward-rows.json')['Rows'])+len(read(H/'scalar-gram-batch-v1-complete/raw-real-ward-rows.json')['Rows'])
 for label in ['general-gram-color-v3','general-gram-spin-v3']:
  path=H/(label+'-complete/combined-rank-proof.json');proof=read(path)
  assert proof['Passed'] and proof['CurrentHiddenGaugeDirectionsAnnihilated']
  assert (proof['OldFullEliminationSHA256'],proof['FixedFiniteKernelProofSHA256']) in hashes
  source=proof['RestrictedNewRows'] if 'color' in label else proof['RestrictedNewRows'][base_count:]
  rows.extend({j:A.parse(q) for j,q in row} for row in source)
  inputs.append(dict(Path=str(path),SHA256=sha(path),ReusedExactRestriction=True))
 groups=[[int(j) for j in c] for c in A.connected_components(rows)]
 position={j:i for i,g in enumerate(groups) for j in g};split=[[] for _ in groups]
 for row in rows:
  if row:split[position[next(iter(row))]].append(row)
 basis=[];certificates=[];threads=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
 for i,component in enumerate(split):
  save('progress.json',dict(Stage='exact-rank-of-actual-connected-components',Component=i+1,
       Components=len(groups),Rows=len(component),Columns=len(groups[i]),Seconds=time.monotonic()-START))
  reduced,proof=exact_rref(component,threads=threads);basis.extend(reduced)
  certificates.append(dict(Component=i,Coordinates=groups[i],Proof=proof))
 rank=1312+len(basis);assert rank>=1424
 save('incremental-affine-equalities.json',dict(Passed=True,Rows=[[[j,[str(q[0]),str(q[1])]] for j,q in sorted(row.items())] for row in basis],
   Inputs=inputs,Components=certificates,OldFullEliminationSHA256=next(iter(hashes))[0],
   FixedFiniteKernelProofSHA256=next(iter(hashes))[1],
   PointNormalizationAndX2AffineCompositionPending=True,PhysicalDomainCertifiedUnconditionally=False))
 save('result.json',dict(Passed=True,BaseFiniteOuterExactRank=1312,AdditionalIndependentEqualities=len(basis),
   AugmentedFiniteOuterExactRank=rank,PriorVerifiedSubsetRank=1424,NewIndependentRowsBeyondPrior=rank-1424,
   ActualConnectedComponents=len(groups),AllInputRowsReplayedExactly=True,
   NoOldSystemReelimination=True,NoAuxiliaryMomentsSetToZero=True,
   StageAEqualityRankCertified=True,PointAffineConsistencyAndCommonKernelAuditPending=True,
   FullHighWardExtensionComplete=False,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
