"""Production sparse raw joint elimination of the full admitted Ward system."""
import gzip,hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(p):
 with (gzip.open(p,'rt') if str(p).endswith('.gz') else Path(p).open()) as f:return json.load(f)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def main():
 sys.setrecursionlimit(50000)
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 from flint import fmpz,ctx
 from finite_field import sqrt_mod
 import high_ward_sparse_joint as J
 workers=max(1,int(os.environ.get('SLURM_CPUS_PER_TASK','1')));ctx.threads=workers
 finite=read(H.parent/'finite-norm-sdp-20261204/finite-moment-coordinates.json');safe=read(R/'finite-norm-sdp-20261204/finite-ward-sdp-v1/chart.json')
 gauges=[J.parse(finite['Direction']),J.parse(safe['GaugeDirection'])];gp,det=J.gauge_chart(gauges)
 U=R/'finite-norm-sdp-20261204/finite-form-strictness-v2';wr=read(U/'results/ward.json');assert wr['Passed'] and wr['ExactRank']==1312
 registry={};sources=[];rows=[];cohorts=[];statistics={}
 def add_file(path,digest,cohort,ward_forms=False):
  path=Path(path);key=str(path)
  if key in registry:assert registry[key]==digest;return
  assert sha(path)==digest;registry[key]=digest;raw=read(path)
  if ward_forms:rawrows=[r['Entries'] for r in raw['Forms']]
  else:assert raw['Passed'];rawrows=raw['Rows']
  first=len(rows);heights=[];nnz=[]
  for rawrow in rawrows:
   original=J.parse(rawrow);row=J.expose_nuisance(original,gauges,gp)
   if ward_forms:assert all(j>=0 for j in row),'Finite baseline must annihilate the two Gram-null directions'
   rows.append(row);cohorts.append(cohort);_,n,h=J.priority(row,cohort);heights.append(h);nnz.append(n)
  sources.append(dict(Path=key,SHA256=digest,FirstRow=first,Rows=len(rawrows),Cohort=cohort))
  stat=statistics.setdefault(str(cohort),dict(Rows=0,NonzeroCoefficients=0,MaximumCoefficientBits=0,MaximumRowNonzeros=0))
  stat['Rows']+=len(rawrows);stat['NonzeroCoefficients']+=sum(nnz);stat['MaximumCoefficientBits']=max([stat['MaximumCoefficientBits']]+heights);stat['MaximumRowNonzeros']=max([stat['MaximumRowNonzeros']]+nnz)
  if len(sources)%16==0:progress('loading-admitted-original-sparse-rows',SourceFiles=len(sources),RealRows=len(rows),LastCohort=cohort)
 add_file(wr['Path'],wr['SHA256'],0,True)
 for i in range(1,9):
  root=H/('general-restrict-s%02d-v1-complete'%i);rec=read(root/'result.json');path=root/'restricted-incremental-basis.json';assert rec['Passed'] and sha(path)==rec['BasisSHA256']
  for source in read(path)['SourceFiles']:add_file(source['Path'],source['SHA256'],1)
 # These original rows were explicitly included by the certified Stage-A join.
 for label in ['p4-batch-v3','scalar-gram-batch-v1','general-gram-color-v3','general-gram-spin-v3']:
  path=H/(label+'-complete/raw-real-ward-rows.json');add_file(path,sha(path),1)
 for label in ['general-parallel-boundary-rank-v1','general-lower-contact-rank-v1']:
  receipt=read(H/(label+'-complete/result.json'));assert receipt['Passed'] and receipt['AllInputRowsReplayed'] and receipt['CombinedRankCertified']
  d=read(H/(label+'-complete/combined-boundary-basis.json'));assert d['Passed'] and d['Proof']['AllInputRowsReplayed']
  for source in d['Sources']:add_file(source['Path'],source['SHA256'],2)
 catalog=read(H/'complete-level19-source-catalog-v1.json');assert catalog['Passed'] and catalog['GeneratedUniqueRawRealRows']==20946
 coverage={tag:set() for tag in ['015','231','123','205','313','503','801','611','421']}
 for source in catalog['Inputs']:
  coverage[source['Tag']].update(source['GlobalSourceIndices']);add_file(source['RawPath'],source['RawSHA256'],3)
 expected={'015':163,'231':315,'123':664,'205':1113,'313':3095,'503':2455,'801':376,'611':1175,'421':1117}
 assert all(coverage[tag]==set(range(n)) for tag,n in expected.items())
 # Column identifiers are remapped monotonically to the explicit nuisance,
 # visible, K, R2, one order, so the exact backend cannot pivot on a target early.
 physical=[j for j in range(6654) if j not in gp and j not in [426,26,0]]
 order=list(range(-133,0))+physical+[426,26,0];position={j:i for i,j in enumerate(order)}
 transformed=[{position[j]:q for j,q in row.items()} for row in rows]
 permutation=sorted(range(len(rows)),key=lambda i:J.priority(rows[i],cohorts[i]));transformed=[transformed[i] for i in permutation]
 rows=None;groups=J.components(transformed)
 profile=dict(Passed=True,InputRows=len(transformed),SourceFiles=sources,RawStatisticsByCohort=statistics,
  ConnectedComponents=[dict(Rows=len(g),Columns=len({j for i in g for j in transformed[i]})) for g in groups],
  GaugePivotRawCoordinates=gp,GaugeMinorDeterminant=list(map(str,det)),OriginalCoordinateOrder=order,
  OrderedInputIndices=permutation,AuxiliaryAndNullColumnsFirst=True,PhysicalTargetsLast=[426,26,0],
  All20946TopSourceIndicesPresent=True,FiniteBaselineRank=1312,Formal1315RowsNotUsed=True,
  Legacy196RowsIncluded=False,DenseOldAffineMapUsed=False,ExactRankCertified=False)
 save('raw-joint-profile.json',profile)
 with gzip.open(S/'raw-joint-original-rows.jsonl.gz','wt',compresslevel=1) as stream:
  for row in transformed:stream.write(json.dumps(J.serial(row),separators=(',',':'))+'\n')
 prime=2**61+1
 while not fmpz(prime).is_prime():prime+=8
 root=sqrt_mod(2,prime);plans=[]
 for ci,indices in enumerate(groups):
  chunk=[transformed[i] for i in indices];columns=sorted({j for row in chunk for j in row})
  progress('raw-sparse-joint-modular-pivot-selection',Component=ci,Components=len(groups),Rows=len(chunk),Columns=len(columns),Embedding='+sqrt2')
  plus=J.modular_plan(chunk,columns,prime,root)
  progress('raw-sparse-joint-modular-pivot-selection',Component=ci,Components=len(groups),Rows=len(chunk),Columns=len(columns),Embedding='-sqrt2')
  minus=J.modular_plan(chunk,columns,prime,(-root)%prime)
  candidate=plus if plus['Rank']>=minus['Rank'] else minus
  same=plus['InputRows']==minus['InputRows'] and plus['PivotColumns']==minus['PivotColumns']
  rec=dict(Component=ci,InputIndices=indices,Plan=candidate,DualEmbeddingRanks=[plus['Rank'],minus['Rank']],DualEmbeddingPivotAgreement=same,Columns=columns)
  plans.append(rec);save('raw-joint-modular-plan.json',dict(Passed=True,Plans=plans,ExactRankCertified=False,OriginalRowsNeverDiscarded=True))
 all_basis=[];proofs=[]
 for rec in plans:
  ci=rec['Component'];indices=rec['InputIndices'];chunk=[transformed[i] for i in indices]
  def status(stage,**d):progress(stage,Component=ci,Components=len(plans),**d)
  try:basis,proof=J.exact_component(chunk,rec['Columns'],rec['Plan'],workers,status)
  except ArithmeticError:
   # A modular prefilter may miss rows. All rows remain available; the
   # certified reference backend provides the exact fallback.
   from high_ward_q2_rref import exact_rref
   status('exact-fallback-with-all-original-rows');basis,proof=exact_rref(chunk,threads=workers)
  all_basis.extend(basis);proofs.append(dict(Component=ci,Proof=proof))
  target=S/('raw-joint-component-%03d.json.gz'%ci)
  with gzip.open(target,'wt',compresslevel=1) as f:json.dump(dict(Passed=True,Rows=[J.serial(row) for row in basis],Proof=proof),f,separators=(',',':'))
  save('raw-joint-completed-components.json',dict(Passed=True,Completed=len(proofs),Total=len(plans),Ranks=[p['Proof']['Rank'] for p in proofs]))
 physical_basis=[row for row in all_basis if min(row)>=133];nuisance=[row for row in all_basis if min(row)<133]
 assert all(all(j>=133 for j in row) for row in physical_basis)
 targets=[position[426],position[26],position[0]];target_relations=[row for row in physical_basis if min(row) in targets]
 rank=len(physical_basis)
 pivotset={min(row) for row in physical_basis};normalization_and_radius_free=position[0] not in pivotset and position[26] not in pivotset
 save('result.json',dict(Passed=True,InputRows=len(transformed),JointExactRank=len(all_basis),EliminatedAuxiliaryAndNullRank=len(nuisance),
  CertifiedPhysicalEqualityRank=rank,FixedRadiusPhysicalVariables=(6652-rank-2 if normalization_and_radius_free else None),NormalizationAndRadiusIndependent=normalization_and_radius_free,
  AllOriginalRowsReplayedExactly=True,Components=len(proofs),PhysicalTargetRelations=[J.serial(row) for row in target_relations],
  PhysicalTargetsNotAssumedFree=True,Legacy196RowsIncluded=False,DenseOldAffineMapUsed=False,
  OriginalCoordinateOrder=order,GaugePivotRawCoordinates=gp,All20946TopSourceIndicesPresent=True,
  FullSDPExportPending=True,NewSDPStarted=False,PrecisionBitsForNextSolver=512,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
