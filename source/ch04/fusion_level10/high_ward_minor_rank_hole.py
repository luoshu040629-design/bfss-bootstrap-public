"""Fill a missing minor direction while retaining all existing exact rows."""
import hashlib,json,multiprocessing,os,sys,time,random
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
ORACLE=None;OPS=None;DIRECTION=None;PRIME=None
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def search(raw):
 mon=tuple(map(tuple,raw));value=0
 for i,q in DIRECTION:value=(value+q*ORACLE.leading_entry(*OPS[i],mon)[0])%PRIME
 return raw,int(value)
def main():
 global ORACLE,OPS,DIRECTION,PRIME
 start=time.monotonic();sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import nmod_mat
 from finite_field import sqrt_mod
 from high_ward_modular_left import FourSplitField,RecursiveModularOracle
 from high_ward_crt_projection import split_primes
 from high_ward_native_q4 import regression
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_probe_cost import split_cost
 cfg=read(HERE/'general-task.json');oldpath=H/cfg['PlanRoot']/'parallel-minor-plan.json';old=read(oldpath);m=old['Dimension']
 assert (old['Grade'],m) in [([6,2,0],308),([10,0,0],53)]
 rows=list(old['PriorRows']);inputs=[];coverage=[]
 for label in cfg['ShardLabels']:
  root=H/(label+'-complete');receipt=read(root/'result.json');assert receipt['Passed'] and receipt['PlanSHA256']==sha(oldpath)
  for i in receipt['Completed']:
   p=root/('probe-'+str(i).zfill(5)+'.json');d=read(p);assert d['Passed'] and d['Monomial']==old['Probes'][i]
   rows.append(d);coverage.append(i);inputs.append(dict(Path=str(p),SHA256=sha(p)))
 assert sorted(coverage)==list(range(len(old['Probes'])))
 trials=[];chosen=None;null=None
 large=split_primes();primes=[old['Prime'],next(large),next(large)]
 for p in primes:
  field=FourSplitField(p,sqrt_mod(2,p),sqrt_mod(-1,p))
  matrix=nmod_mat([[field.parse(q)[0] for q in row['Coefficients']] for row in rows],p);reduced,rank=matrix.rref()
  trials.append(dict(Prime=p,Rank=rank));chosen=p
  if rank==m:break
  assert rank==m-1,('This worker requires exactly one missing direction',rank,m)
  pivots=[next(j for j in range(m) if int(reduced[i,j])) for i in range(rank)]
  free=next(j for j in range(m) if j not in set(pivots));null=[0]*m;null[free]=1
  for i,j in enumerate(pivots):null[j]=-int(reduced[i,free])%p
  assert all(sum(int(matrix[i,j])*null[j] for j in range(m))%p==0 for i in range(matrix.nrows()))
 proof=dict(Passed=True,PriorPlanSHA256=sha(oldpath),PriorExactRows=len(rows),PrimeRankTrials=trials,
  NoOldExactRowDiscarded=True,NoCoordinateRemoved=True)
 (S/'prior-row-rank-proof.json').write_text(json.dumps(proof,indent=2))
 if rank<m:
  k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
  from source.ch04.full_color_rotation import ward as W
  exact=CoefficientOracle(k,W);ORACLE=RecursiveModularOracle(exact,field);OPS=[(o['Block'],o['Left'],o['Right']) for o in old['Operators']]
  DIRECTION=[(i,q) for i,q in enumerate(null) if q];PRIME=chosen
  proof['NullDirection']=[[i,str(q)] for i,q in DIRECTION]
  (S/'prior-row-rank-proof.json').write_text(json.dumps(proof,indent=2))
  probes=list(old['ReservedHigherCostProbes'])
  if cfg.get('BroadPhysicalProbeSearch'):
   grade=old['Grade'];assert all(v%2==0 for v in grade) and grade[2]==0
   rng=random.Random(3102623+sum((i+1)*v for i,v in enumerate(grade)))
   seen={tuple(map(tuple,row['Monomial'])) for row in rows}|{tuple(map(tuple,mon)) for mon in probes}
   buckets={};generated=[];budget=cfg.get('CandidateBudget',12000)
   physical=[sorted(exact.reverse[field]) for field in ['X','P']]
   for attempt in range(10*budget):
    half=tuple(tuple(sorted(rng.choices(physical[i],k=grade[i]//2))) for i in range(2))+((),)
    weight=exact.weight(half);bucket=buckets.setdefault(weight,[])
    other=rng.choice(bucket) if bucket and attempt%3 else half
    before=exact.dagger_preimage(other)[0];mon=tuple(tuple(sorted(a+b)) for a,b in zip(half,before))
    assert tuple(map(len,mon))==tuple(grade) and not any(exact.weight(mon))
    if mon not in seen:seen.add(mon);generated.append(list(map(list,mon)))
    if len(bucket)<32:bucket.append(half)
    if len(generated)>=budget:break
   assert generated
   generated.sort(key=lambda mon:(split_cost(mon),mon));probes=generated+probes
   proof.update(BroadPhysicalProbeCandidates=len(generated),ProbeConstruction='independent physical half-monomials matched by Cartan weight',
    ExistingGramBasisAndAllCoordinatesRetained=True)
   (S/'prior-row-rank-proof.json').write_text(json.dumps(proof,indent=2))
  else:probes.sort(key=lambda mon:(-split_cost(mon),mon))
  assert probes
  workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);witness=None;tested=0
  with multiprocessing.get_context('fork').Pool(workers,maxtasksperchild=16) as pool:
   for raw,dot in pool.imap_unordered(search,probes,chunksize=1):
    tested+=1
    (S/'progress.json').write_text(json.dumps(dict(Stage='testing-only-the-missing-minor-direction',Tested=tested,Total=len(probes),NonzeroDirectionTerms=len(DIRECTION))))
    if dot:witness=(raw,dot);pool.terminate();break
  proof.update(CandidateProbesTested=tested,NonzeroDirectionTerms=len(DIRECTION))
  (S/'prior-row-rank-proof.json').write_text(json.dumps(proof,indent=2))
  assert witness,'Candidate probes did not fill the missing direction; all exact rows preserved for further expansion'
  raw,dot=witness;native,gate=regression(exact.Q);oracle=RecursiveModularOracle(exact,native);mon=tuple(map(tuple,raw))
  coefficients=[native.serial(oracle.leading_entry(*op,mon)) for op in OPS]
  value=sum(q*field.parse(coefficients[i])[0] for i,q in DIRECTION)%chosen
  assert value==dot and value,'The native exact witness must reproduce the nonzero modular direction'
  for i in range(min(8,m)):assert coefficients[i]==exact.Q.serial(exact.leading_entry(*OPS[i],mon))
  row=dict(Passed=True,Monomial=raw,Coefficients=coefficients);rows.append(row)
  (S/'rank-hole-witness-row.json').write_text(json.dumps(row))
  proof.update(NonzeroDirectionTerms=len(DIRECTION),CandidateProbesTested=tested,NonzeroResidual=dot,
   MissingDirectionExactlyFilled=True,NativeArithmeticRegression=gate,CanonicalExactCoefficientsCompared=min(8,m),WitnessSHA256=sha(S/'rank-hole-witness-row.json'))
 else:proof.update(MissingDirectionExactlyFilled=False,PreviousRankLossWasPrimeDependent=True)
 plan=dict(old);plan.update(PriorRows=rows,Probes=[],ExistingExactRowsReused=len(rows)-int('WitnessSHA256' in proof),Prime=chosen,
  PriorExactCoefficientInputs=inputs,PriorPlanSHA256=sha(oldpath),RankHoleExtensionProof=proof)
 path=S/'parallel-minor-plan.json';path.write_text(json.dumps(plan,separators=(',',':')))
 (S/'rank-hole-extension-proof.json').write_text(json.dumps(proof,indent=2))
 (S/'result.json').write_text(json.dumps(dict(Passed=True,Grade=old['Grade'],Dimension=m,PlanSHA256=sha(path),
  ExistingExactRowsReused=plan['ExistingExactRowsReused'],AddedExactRows=int('WitnessSHA256' in proof),Seconds=time.monotonic()-start)))
if __name__=='__main__':main()
