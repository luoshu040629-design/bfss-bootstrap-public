"""Export512bit low-level SDPA fragments, exact scaling and visibility quotient."""
import base64,concurrent.futures,gzip,hashlib,json,os,shutil,tarfile,time,traceback
from contextlib import ExitStack
from functools import lru_cache
from pathlib import Path
from flint import fmpq as F,arb,ctx
import lower_complete_raw_gram_worker_v2 as G
import lower_complete_affine_gram_worker_v1 as A
ROOT=G.ROOT;R=G.R;H=G.H;START=time.monotonic();SCRATCH=Path('/tmp/su3-high-Ward-lower-complete-679-native-export-v1');sha=G.sha;save=G.save;read=G.read;available=G.available
Z=A.Z;ONE=A.ONE;add=A.add;mul=A.mul;neg=A.neg;inv=A.inv;acc=A.acc;parse=A.parse;ser=A.ser
POINTS={'0.375':'3/8','0.436667':'131/300','0.593333':'89/150','0.750000':'3/4','0.906667':'68/75','1.063333':'319/300','1.220000':'61/50','1.5':'3/2'}
def emit(kind,**data):print(json.dumps(dict(Type=kind,Seconds=time.monotonic()-START,**data),separators=(',',':')),flush=True)
def bound(q):return abs(q[0])+2*abs(q[1])
def power(q):
 assert q>0;e=int(q.numerator).bit_length()-int(q.denominator).bit_length()
 while F(2)**e<q:e+=1
 while F(2)**(e-1)>=q:e-=1
 return e
@lru_cache(100000)
def decimal(q):
 if q==Z:return '0'
 old=ctx.prec
 try:
  while True:
   v=arb(q[0])+arb(2).sqrt()*arb(q[1]);s=v.str(260,radius=False)
   if not v.contains(0) and (v-arb(s)).abs_upper()<v.abs_lower()*arb('1e-250'):return s
   ctx.prec*=2;assert ctx.prec<=32768
 finally:ctx.prec=old
def scan_level(l,blocks,freeraw,source_root):
 basis={};bounds={j:F(0) for j in freeraw};inputrows=0
 for rec in sorted(blocks,key=lambda r:-r['Coefficients']):
  path=source_root/rec['Path'];assert sha(path)==rec['SHA256']
  with gzip.open(path,'rt') as f:d=json.load(f)
  for form in d['Forms']:
   row={j:parse(tuple(q)) for j,q in form['Entries'] if j!=0};assert set(row)<=set(freeraw)
   for j,q in row.items():bounds[j]=max(bounds[j],bound(q))
   inputrows+=1
   if len(basis)==len(freeraw):continue
   while row:
    p=min(row)
    if p not in basis:
     scale=inv(row[p]);basis[p]={j:mul(q,scale) for j,q in row.items()};break
    w=row[p]
    for j,q in basis[p].items():acc(row,j,neg(mul(w,q)))
 pivots=sorted(basis);unused=sorted(set(freeraw)-set(pivots));kernels=[]
 for c in unused:
  v={c:ONE}
  for p in reversed(pivots):
   value=Z
   for j,q in basis[p].items():
    if j!=p:value=add(value,mul(q,v.get(j,Z)))
   if value!=Z:v[p]=neg(value)
  assert v.get(26,Z)==Z and v.get(426,Z)==Z,'A Gram-invisible direction changes K or radius'
  kernels.append([[j,ser(q)] for j,q in sorted(v.items())])
 assert 26 in pivots and 426 in pivots
 fixed=[j for j in pivots if j!=426];order=fixed+[426];powers={j:-power(bounds[j]) for j in pivots};native={j:i+1 for i,j in enumerate(order)}
 return dict(Level=l,OriginalFreeRawCoordinates=freeraw,FixedNativeRawCoordinates=fixed,GlobalNativeRawCoordinates=order,NativeIndexByRawCoordinate=native,VariablePowersTwo=powers,InvisibleKernel=kernels,GramVariableRank=len(pivots),InputFreeCoordinates=len(freeraw),AllGramCoefficientRowsReplayedThroughExactSpan=True,CoefficientRowsReplayed=inputrows,AllInvisibleDirectionsExactlyKAndR2Orthogonal=True,InvisibleVariablesHaveAnExactFeasibleRepresentativeWithFreeComponentsZero=True,NoUndefinedMomentSetToZero=True)
def convert(task):
 l,rec,plan,source_root,nativeblock=task;ctx.prec=1536;ctx.threads=1;path=Path(source_root)/rec['Path'];assert sha(path)==rec['SHA256']
 with gzip.open(path,'rt') as f:d=json.load(f)
 n=rec['ReducedRealOrder'];assert n>0;rows=[F(0) for i in range(n)];active=set(plan['GlobalNativeRawCoordinates']);powers={int(j):v for j,v in plan['VariablePowersTwo'].items()};indices={int(j):v for j,v in plan['NativeIndexByRawCoordinate'].items()};forms=[]
 for form in d['Forms']:
  _,bi,i,j=form['Label'];poly={k:parse(tuple(q)) for k,q in form['Entries']};forms.append((i,j,poly))
  for k,q in poly.items():
   if k==0:b=bound(q)
   elif k==426:b=max(10*bound(q),bound(q)*F(2)**powers[k])
   elif k in active:b=bound(q)*F(2)**powers[k]
   else:continue
   rows[i]=max(rows[i],b);rows[j]=max(rows[j],b)
 assert all(v>0 for v in rows);rp=[-((power(v)+1)//2) for v in rows];folder=SCRATCH/('parts/level-%d/%03d'%(l,rec['OriginalBlockIndex']));folder.mkdir(parents=True,exist_ok=True)
 paths={'variables':folder/'variables.gz','radius':folder/'radius.gz','base':folder/'base.gz'};paths.update({label:folder/(label+'.constants.gz') for label in POINTS});counts={k:0 for k in paths}
 with ExitStack() as stack:
  streams={k:stack.enter_context(gzip.open(p,'wt',compresslevel=1)) for k,p in paths.items()}
  def output(label,k,i,j,q):
   if q==Z:return
   streams[label].write('%d %d %d %d %s\n'%(k,nativeblock,i+1,j+1,decimal(q)));counts[label]+=1
  for i,j,poly in forms:
   factor=F(2)**(rp[i]+rp[j]);q0=poly.get(0,Z);qrad=poly.get(426,Z)
   output('base',0,i,j,tuple(-factor*v for v in q0))
   for k,q in poly.items():
    if k not in active:continue
    transformed=tuple(v*factor*F(2)**powers[k] for v in q);assert tuple(v/(factor*F(2)**powers[k]) for v in transformed)==q
    output('radius' if k==426 else 'variables',indices[k],i,j,transformed)
   for label,x2 in POINTS.items():
    q=add(q0,mul(qrad,(F(0),F(9,4)*F(x2))));output(label,0,i,j,tuple(-factor*v for v in q))
 return dict(Level=l,OriginalBlockIndex=rec['OriginalBlockIndex'],NativeBlock=nativeblock,Order=n,Rows=rp,SourceExactSHA256=rec['SHA256'],Files={k:dict(Path=str(p),SHA256=sha(p),Bytes=p.stat().st_size,NativeRecords=counts[k]) for k,p in paths.items()},AllExactScalingInverseIdentitiesPassed=True)
def main():
 ctx.prec=1536;assert available()>=64*1024**3 and shutil.disk_usage('/tmp').free>16*1024**3;SCRATCH.mkdir(exist_ok=True);assert not (SCRATCH/'extraction.json').exists();pr=read(ROOT/'affine-gram-projection-v1/result.json');er=read(ROOT/'exact-elimination-v1/result.json');assert pr['AllMembersSHA256Verified'] and er['AllMembersSHA256Verified'];projection=read(pr['Extraction']);exact=read(er['Extraction']);source_root=ROOT/'affine-gram-projection-v1/complete';plans={};tasks=[]
 for l in [6,7,9]:
  level=projection['Levels'][str(l)];item=exact['Levels'][str(l)];chart=ROOT/'exact-elimination-v1/complete'/item['ChartPath'];assert sha(chart)==item['ChartSHA256']
  with gzip.open(chart,'rt') as f:d=json.load(f)
  emit('lower-native-export-rank',Level=l,Blocks=level['ActiveRealPSDCones']);plan=scan_level(l,level['BlocksData'],[j for j in d['RawFreeCoordinates'] if j!=0],source_root);plans[str(l)]=plan
  for nativeblock,rec in enumerate((r for r in level['BlocksData'] if r['ReducedRealOrder']>0),1):tasks.append((l,rec,plan,str(source_root),nativeblock))
 workers=max(1,min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),int((available()-32*1024**3)//(4*1024**3))));emit('lower-native-export-start',Blocks=len(tasks),Workers=workers);done=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
  pending={pool.submit(convert,t):(t[0],t[1]['OriginalBlockIndex']) for t in sorted(tasks,key=lambda x:-x[1]['Coefficients'])}
  for future in concurrent.futures.as_completed(pending):
   done.append(future.result());emit('lower-native-export-progress',BlocksDone=len(done),ExpectedBlocks=len(tasks),AvailableRAM=available())
 levels={}
 for key,plan in plans.items():
  l=int(key);blocks=sorted((r for r in done if r['Level']==l),key=lambda r:r['NativeBlock']);assert len(blocks)==projection['Levels'][key]['ActiveRealPSDCones'];folder=SCRATCH/('native/level-%d'%l);folder.mkdir(parents=True,exist_ok=True);files={}
  for kind in ['variables','radius','base']+list(POINTS):
   path=folder/(kind+'.dat-s.gz')
   with path.open('wb') as dst:
    for block in blocks:
     rec=block['Files'][kind];assert sha(rec['Path'])==rec['SHA256']
     with Path(rec['Path']).open('rb') as src:shutil.copyfileobj(src,dst,4*1024**2)
   files[kind]=dict(Path=str(path.relative_to(SCRATCH)),SHA256=sha(path),Bytes=path.stat().st_size,NativeRecords=sum(b['Files'][kind]['NativeRecords'] for b in blocks))
  fixed=plan['FixedNativeRawCoordinates'];glob=plan['GlobalNativeRawCoordinates'];indices=plan['NativeIndexByRawCoordinate'];powers=plan['VariablePowersTwo'];orders=[b['Order'] for b in blocks]
  def header(coords,target,sign):
   objective=[Z for c in coords];raw=26 if target=='K' else 426;coefficient=(F(0),F(1,9) if target=='K' else F(2,9));objective[coords.index(raw)]=tuple(sign*v*F(2)**powers[raw] for v in coefficient)
   return '* sdpb.objectiveConst 0\n%d\n%d\n%s\n%s\n'%(len(coords),len(orders),' '.join(map(str,orders)),' '.join(decimal(q) for q in objective))
  levels[key]=dict(Level=l,Variables=len(fixed),GlobalVariables=len(glob),Blocks=len(blocks),Orders=orders,Headers=dict(Klower=header(fixed,'K',1),Kupper=header(fixed,'K',-1),xmin=header(glob,'x2',1),xmax=header(glob,'x2',-1)),Files=files,CoordinatePlan=plan,BlockScaling=[{k:v for k,v in b.items() if k!='Files'} for b in blocks],KObjective='sqrt(2)/9*raw26',X2Objective='2*sqrt(2)/9*raw426',FixedR2Rule='raw426=9*sqrt(2)/4*x2',RelativeCoefficientRoundingBound='1e-250')
 result=dict(Passed=True,Stage='512bit-low-level-native-input-fragments-exported',Levels=levels,Points=POINTS,PrecisionBits=512,Runtime=str(R/'finite-norm-sdp-20261204/runtime-sandbox-v1'),DataRoot=str(R),SourceAffineGramExtractionSHA256=pr['ExtractionSHA256'],NativeSDPReady=True,NativeSDPStarted=False,Level10JobsUnchanged=True,NoTimeReversalOrCPFoldUsed=True,Seconds=time.monotonic()-START);save(SCRATCH/'extraction.json',result)
 members=[SCRATCH/'extraction.json']+[p for p in sorted((SCRATCH/'native').rglob('*')) if p.is_file()];files=[dict(Path=str(p.relative_to(SCRATCH)),SHA256=sha(p),Bytes=p.stat().st_size) for p in members];save(SCRATCH/'archive-members.json',dict(Passed=True,Files=files));archive=SCRATCH.with_suffix('.tar.gz')
 with tarfile.open(archive,'w:gz',compresslevel=1) as tf:
  for p in members+[SCRATCH/'archive-members.json']:tf.add(p,arcname=str(p.relative_to(SCRATCH)),recursive=False)
 with archive.open('rb') as f:
  offset=0
  for data in iter(lambda:f.read(128*1024),b''):
   emit('archive-chunk',Offset=offset,Data=base64.b64encode(data).decode('ascii'),SHA256=hashlib.sha256(data).hexdigest());offset+=len(data)
 emit('lower-native-export-complete',Passed=True,ArchiveSHA256=sha(archive),ArchiveBytes=archive.stat().st_size,FileCount=len(files)+1,Levels={k:{i:v for i,v in row.items() if i in ['Level','Variables','GlobalVariables','Blocks','Orders']} for k,row in levels.items()},NativeSDPReady=True)
if __name__=='__main__':
 try:main()
 except BaseException:emit('lower-native-export-error',Passed=False,Error=traceback.format_exc(),NoScientificJobStopped=True);raise
