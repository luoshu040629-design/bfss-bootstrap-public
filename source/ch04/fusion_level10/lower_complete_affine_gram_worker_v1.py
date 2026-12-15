"""Apply each independently certified chart and remove its exact common kernel."""
import base64,concurrent.futures,gzip,hashlib,json,os,tarfile,time,traceback
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from flint import fmpq
import lower_complete_raw_gram_worker_v2 as G
ROOT=G.ROOT;R=G.R;H=G.H;START=time.monotonic();SCRATCH=Path('/tmp/su3-high-Ward-lower-complete-679-affine-Gram-v1');sha=G.sha;save=G.save;read=G.read;available=G.available
Z=(fmpq(0),fmpq(0));ONE=(fmpq(1),fmpq(0))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def inv(a):
 d=a[0]*a[0]-2*a[1]*a[1];assert d;return a[0]/d,-a[1]/d
def acc(row,j,q):
 q=add(row.get(j,Z),q)
 if q!=Z:row[j]=q
 elif j in row:del row[j]
@lru_cache(100000)
def parse(q):return tuple(fmpq(v) for v in q)
def ser(q):return list(map(str,q))
def emit(kind,**data):print(json.dumps(dict(Type=kind,Seconds=time.monotonic()-START,**data),separators=(',',':')),flush=True)
def project(task):
 l,rec,chartpath,chartsha,gramroot=task;assert available()>24*1024**3;assert sha(chartpath)==chartsha
 with gzip.open(chartpath,'rt') as f:chart=json.load(f)
 expressions={int(j):[(int(k),parse(tuple(q))) for k,q in terms] for j,terms in chart['RawCoordinateExpressions'].items()};raw=Path(gramroot)/rec['Path'];assert sha(raw)==rec['SHA256']
 with gzip.open(raw,'rt') as f:data=json.load(f)
 forms={}
 for form in data['Forms']:
  _,bi,i,j,part=form['Label'];row={}
  for c,text in form['Entries']:
   q=parse(tuple(text))
   for k,v in expressions[c]:acc(row,k,mul(q,v))
  if row:forms[i,j,part]=row
 n=data['Order'];realonly=all(part==0 for i,j,part in forms);nr=n if realonly else 2*n;matrices=defaultdict(lambda:defaultdict(dict))
 def put(i,j,poly,sign=1):
  for k,q in poly.items():acc(matrices[k][i],j,q if sign==1 else neg(q))
 for (i,j,part),poly in forms.items():
  if part==0:
   put(i,j,poly)
   if i!=j:put(j,i,poly)
   if not realonly:
    put(i+n,j+n,poly)
    if i!=j:put(j+n,i+n,poly)
  else:
   assert i<j;put(i,j+n,poly,-1);put(j,i+n,poly);put(i+n,j,poly);put(j+n,i,poly,-1)
 basis={};replayed=0
 for variable,matrix in sorted(matrices.items()):
  for i,source in sorted(matrix.items()):
   for j,q in source.items():assert matrix.get(j,{}).get(i,Z)==q,'Realification is not exactly symmetric'
   row=dict(source)
   while row:
    pivot=min(row)
    if pivot not in basis:
     scale=inv(row[pivot]);basis[pivot]={j:mul(q,scale) for j,q in row.items()};break
    weight=row[pivot]
    for j,q in basis[pivot].items():acc(row,j,neg(mul(weight,q)))
   replayed+=1
 pivots=sorted(basis);free=sorted(set(range(nr))-set(pivots));kernels=[]
 for j in free:
  vec={j:ONE}
  for p in reversed(pivots):
   value=Z
   for k,q in basis[p].items():
    if k!=p and k in vec:value=add(value,mul(q,vec[k]))
   if value!=Z:vec[p]=neg(value)
  for row in basis.values():
   value=Z
   for k,q in row.items():value=add(value,mul(q,vec.get(k,Z)))
   assert value==Z
  kernels.append([[i,ser(q)] for i,q in sorted(vec.items())])
 pos={j:i for i,j in enumerate(pivots)};reduced=defaultdict(dict)
 for k,matrix in matrices.items():
  for i,row in matrix.items():
   if i not in pos:continue
   for j,q in row.items():
    if j in pos and i<=j and q!=Z:acc(reduced[pos[i],pos[j]],k,q)
 result=dict(Passed=True,Level=l,OriginalBlockIndex=rec['OriginalBlockIndex'],Color=rec['Color'],Spin=rec['Spin'],RepresentationDimension=rec['RepresentationDimension'],ComplexOrder=n,ExactlyReal=realonly,FullRealOrder=nr,ReducedRealOrder=len(pivots),PrincipalRealIndices=pivots,CommonKernelDimension=len(kernels),ExactCommonKernel=kernels,AllCoefficientRowsReplayedThroughExactElimination=True,CoefficientRowsReplayed=replayed,NoOtherLevelChartUsed=True,NoConditionalLevel10KernelUsed=True,PSDConstraintExactlyEquivalentByComplementToCommonKernel=True,ChartSHA256=chartsha,RawGramSHA256=rec['SHA256'],Forms=[dict(Label=['real-entry',rec['OriginalBlockIndex'],i,j],Entries=[[k,ser(q)] for k,q in sorted(row.items())]) for (i,j),row in sorted(reduced.items()) if row])
 path=SCRATCH/('level-%d/blocks/%03d.json.gz'%(l,rec['OriginalBlockIndex']));path.parent.mkdir(parents=True,exist_ok=True)
 with gzip.open(path,'wt',compresslevel=1) as f:json.dump(result,f,separators=(',',':'))
 return dict(Level=l,OriginalBlockIndex=rec['OriginalBlockIndex'],ComplexOrder=n,FullRealOrder=nr,ReducedRealOrder=len(pivots),CommonKernelDimension=len(kernels),ExactlyReal=realonly,Forms=len(result['Forms']),Coefficients=sum(len(r['Entries']) for r in result['Forms']),Path=str(path.relative_to(SCRATCH)),SHA256=sha(path))
def main():
 assert available()>=64*1024**3;SCRATCH.mkdir(exist_ok=True);assert not (SCRATCH/'extraction.json').exists();er=read(ROOT/'exact-elimination-v1/result.json');gr=read(ROOT/'raw-gram-extraction-v2/result.json');assert er['AllMembersSHA256Verified'] and gr['AllMembersSHA256Verified'];exact=read(er['Extraction']);gram=read(gr['Extraction']);tasks=[]
 for l in [6,7,9]:
  item=exact['Levels'][str(l)];chart=ROOT/'exact-elimination-v1/complete'/item['ChartPath']
  for block in gram['Levels'][str(l)]['BlocksData']:tasks.append((l,block,str(chart),item['ChartSHA256'],str(ROOT/'raw-gram-extraction-v2/complete')))
 workers=max(1,min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),int((available()-32*1024**3)//(4*1024**3))));emit('lower-affine-Gram-start',Blocks=len(tasks),Workers=workers);done=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
  pending={pool.submit(project,t):(t[0],t[1]['OriginalBlockIndex']) for t in sorted(tasks,key=lambda x:-x[1]['Coefficients'])}
  for future in concurrent.futures.as_completed(pending):
   done.append(future.result());emit('lower-affine-Gram-progress',BlocksDone=len(done),ExpectedBlocks=len(tasks),Last=done[-1],AvailableRAM=available())
 levels={}
 for l in [6,7,9]:
  rows=sorted((r for r in done if r['Level']==l),key=lambda r:r['OriginalBlockIndex']);assert len(rows)==len(gram['Levels'][str(l)]['BlocksData']);levels[str(l)]=dict(Level=l,OriginalSelectedHermitianBlocks=len(rows),ActiveRealPSDCones=sum(r['ReducedRealOrder']>0 for r in rows),ComplexRowOrder=sum(r['ComplexOrder'] for r in rows),FullRealOrder=sum(r['FullRealOrder'] for r in rows),ReducedRealOrder=sum(r['ReducedRealOrder'] for r in rows),ExactCommonKernelDimensionsRemoved=sum(r['CommonKernelDimension'] for r in rows),FixedRadiusFreeVariables=exact['Levels'][str(l)]['FixedRadiusFreeVariables'],Forms=sum(r['Forms'] for r in rows),Coefficients=sum(r['Coefficients'] for r in rows),BlocksData=rows)
 result=dict(Passed=True,Stage='independent-affine-Gram-and-exact-common-kernel-projection-complete',Levels=levels,SourceExactChartExtractionSHA256=er['ExtractionSHA256'],AllBlocksRealifiedCorrectly=True,AllCommonKernelsDerivedIndependentlyAtOwnLevel=True,NoTimeReversalOrCPFoldUsed=True,NativeSDPReady=False,Level10JobsUnchanged=True,Seconds=time.monotonic()-START);save(SCRATCH/'extraction.json',result)
 files=[dict(Path=str(p.relative_to(SCRATCH)),SHA256=sha(p),Bytes=p.stat().st_size) for p in sorted(SCRATCH.rglob('*')) if p.is_file()];save(SCRATCH/'archive-members.json',dict(Passed=True,Files=files));archive=SCRATCH.with_suffix('.tar.gz')
 with tarfile.open(archive,'w:gz',compresslevel=1) as tf:
  for p in sorted(SCRATCH.rglob('*')):
   if p.is_file():tf.add(p,arcname=str(p.relative_to(SCRATCH)),recursive=False)
 with archive.open('rb') as f:
  offset=0
  for data in iter(lambda:f.read(128*1024),b''):
   emit('archive-chunk',Offset=offset,Data=base64.b64encode(data).decode('ascii'),SHA256=hashlib.sha256(data).hexdigest());offset+=len(data)
 emit('lower-affine-Gram-complete',Passed=True,ArchiveSHA256=sha(archive),ArchiveBytes=archive.stat().st_size,FileCount=len(files)+1,Levels={k:{i:v for i,v in row.items() if i!='BlocksData'} for k,row in levels.items()},NativeSDPReady=False)
if __name__=='__main__':
 try:main()
 except BaseException:emit('lower-affine-Gram-error',Passed=False,Error=traceback.format_exc(),NoScientificJobStopped=True);raise
