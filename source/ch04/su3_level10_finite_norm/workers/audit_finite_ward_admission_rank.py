"""Compare finite-outer-row Ward span to the original full equality span."""
import gzip,hashlib,json,math,os,re,struct,time,traceback
from functools import lru_cache
from pathlib import Path
import flint
from flint import nmod_mat
import finite_ward_admission as A
R,D,H=A.R,A.D,A.H;F=R/'finite-norm-sdp-20261204';root=F/'finite-ward-admission-rank-v1';root.mkdir(exist_ok=True)
for name in ['results','logs']:(root/name).mkdir(exist_ok=True)
rank=int(os.environ.get('SLURM_PROCID','0'));started=time.monotonic();plan=A.build_plan();groups=plan['Groups'];assert len(groups)==int(os.environ.get('SLURM_NTASKS','1'))==6
def save(path,d):
 tmp=path.with_name(path.name+'.%d.tmp'%os.getpid());tmp.write_text(json.dumps(d,indent=2));os.replace(str(tmp),str(path))
def status(stage,**kw):save(root/'logs'/('rank%02d.json'%rank),dict(Stage=stage,Rank=rank,Seconds=time.monotonic()-started,**kw))
try:
 assert A.sha(D/'global-Ward/global-elimination-index.json')=='8d997fd680f4b6ccf0b5534d88b55642f9d388b49451c7bf2b7cfa6bf3404f12'
 cfg=A.read(F/'config.json');assert cfg['Sources'][str(H/'finite-moment-coordinates.json')]==A.sha(H/'finite-moment-coordinates.json')
 assembly=A.read(D/'global-Ward/assembly-result.json');source=R/assembly['Path'];assert assembly['SHA256']=='656db994a608a1ccb38599d90e4c0366b5419fcbad180449ad7850eaacd5c6d1' and A.sha(source)==assembly['SHA256'];before=source.stat()
 prime=1000033;assert all(prime%d for d in range(2,math.isqrt(prime)+1));sqrt2=next(k for k in range(2,prime) if k*k%prime==2)
 @lru_cache(120000)
 def rational(text):
  a,sep,b=text.partition('/');den=int(b) if sep else 1;assert den%prime;return int(a)%prime*pow(den%prime,prime-2,prime)%prime
 def embed(q):return (rational(q[0])+sqrt2*rational(q[1]))%prime
 group=groups[rank];rows={r:i for i,r in enumerate(group['NewRows'])};columns={c:i for i,c in enumerate(group['PivotColumns'])};expected=group['ExpectedRank'];assert len(columns)==expected
 reverse={}
 for old,terms in plan['Reverse'].items():
  v=[(rows[new],embed(q)) for new,q in terms if new in rows]
  if v:reverse[old]=v
 matrix=nmod_mat(len(rows),len(columns),prime);seen=set();records=0;updates=0;digest=hashlib.sha256();status('reading-original-pivot-columns',Rows=len(rows),Columns=len(columns),ExpectedRank=expected)
 with gzip.open(source,'rt') as stream:
  next(stream)
  for line in stream:
   match=re.search(r'"Column"\s*:\s*(\d+)',line[:120]);assert match
   col=int(match.group(1))
   if col not in columns:continue
   data=json.loads(line);assert data['Column']==col and col not in seen;seen.add(col);j=columns[col]
   for old,q in data['Entries']:
    records+=1
    if old not in reverse:continue
    coefficient=embed(q)
    for i,weight in reverse[old]:
     value=coefficient*weight%prime;matrix[i,j]=(int(matrix[i,j])+value)%prime;digest.update(struct.pack('<IIIQ',i,j,old,value));updates+=1
   if len(seen)%50==0:status('reading-original-pivot-columns',ColumnsRead=len(seen),TotalColumns=len(columns),Updates=updates)
 assert seen==set(columns);after=source.stat();assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns)
 status('exact-modular-rank',Rows=len(rows),Columns=len(columns));achieved=matrix.rank();assert achieved<=expected
 result=dict(Passed=True,GroupID=group['ID'],OriginalComponents=group['Components'],FiniteOuterRows=len(rows),PivotColumns=len(columns),Prime=prime,Sqrt2Residue=sqrt2,ModularRankLowerBound=achieved,FullSystemExactRankUpperBound=expected,FullRankCovered=achieved==expected,OriginalSourceSHA256=assembly['SHA256'],MetadataSources=plan['Sources'],SparseUpdateSHA256=digest.hexdigest(),CoefficientRecordsRead=records,MatrixUpdates=updates,FlintVersion=flint.__version__,PhysicalDomainFullyCertified=False,NumericalBoundCertified=False,Seconds=time.monotonic()-started)
 save(root/'results'/('group%02d.json'%group['ID']),result);status('group-complete',RankLowerBound=achieved,ExpectedRank=expected)
 if rank==0:
  deadline=time.monotonic()+720
  while len(list((root/'results').glob('group*.json')))<len(groups):
   assert time.monotonic()<deadline,'timed out waiting for modular rank groups';time.sleep(2)
  results=[A.read(p) for p in (root/'results').glob('group*.json')];assert len(results)==6 and all(r['Passed'] and r['MetadataSources']==plan['Sources'] and r['OriginalSourceSHA256']==assembly['SHA256'] for r in results)
  total=sum(r['ModularRankLowerBound'] for r in results);upper=sum(r['FullSystemExactRankUpperBound'] for r in results);assert upper==1315
  out=dict(Passed=True,FiniteOuterModularRankLowerBound=total,FullGeneratedExactRank=upper,AllFullGeneratedRowsInFiniteOuterWardSpan=total==upper,UncoveredRankAtThisPrime=upper-total,FiniteRowTransformIsExactSubset=True,ProjectedExceptionalRowsUsed=False,FiniteOuterRealRows=plan['Summary']['FiniteOuterRealRows'],OriginalRowContainedRealRows=13038,Prime=prime,Summary=plan['Summary'],Groups=results,PhysicalDomainFullyCertified=False,RawWardGenerationFullyIndependent=False,NumericalBoundCertified=False,Seconds=time.monotonic()-started)
  save(root/'result.json',out);print(json.dumps(out),flush=True)
except BaseException:
 save(root/'logs'/('rank%02d.error.json'%rank),dict(Passed=False,Rank=rank,Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
