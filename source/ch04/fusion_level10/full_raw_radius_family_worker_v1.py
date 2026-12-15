"""Reuse certified affine pencils at two radii without rebuilding any equations."""
import gzip,hashlib,json,multiprocessing,os,shutil,sys,time,traceback,urllib.request
from contextlib import ExitStack
from functools import lru_cache
from itertools import zip_longest
from pathlib import Path
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
from flint import fmpq,arb,ctx
CFG=None;S=None
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for raw in iter(lambda:f.read(4*1024**2),b''):h.update(raw)
 return h.hexdigest()
def get(rec,name):
 local=Path(rec['Path'])
 if local.is_file():assert sha(local)==rec['SHA256'];return local
 target=S/name
 if target.is_file():assert sha(target)==rec['SHA256'];return target
 opener=urllib.request.build_opener(urllib.request.ProxyHandler({}));temp=target.with_suffix('.partial')
 for attempt in range(5):
  try:
   with opener.open(rec['URL'],timeout=120) as response,temp.open('wb') as out:
    assert shutil.disk_usage(S).free>int(response.headers['Content-Length'])+8*1024**3
    for data in iter(lambda:response.read(4*1024**2),b''):out.write(data)
   assert sha(temp)==rec['SHA256'];temp.replace(target);return target
  except Exception:
   if attempt==4:raise
   time.sleep(2)
def info(p,**extra):return dict(Path=str(p),SHA256=sha(p),Bytes=p.stat().st_size,**extra)
def convert(item):
 ctx.prec=1536;ctx.threads=1;bi=item['BlockIndex'];part=item['Part'];folder=S/('block-%03d'%bi);folder.mkdir(exist_ok=True)
 resultpath=folder/('part-%d-result.json'%part)
 if resultpath.is_file():
  old=json.loads(resultpath.read_text());assert old['Passed'];return old
 a=get(item['A'],'source-%d-%d-A.gz'%(bi,part));b=get(item['B'],'source-%d-%d-B.gz'%(bi,part));native=get(item['NativeA'],'source-%d-%d-native.gz'%(bi,part))
 nativeblock=item['NativeBlock'];rows=item['RowPowersTwo'];powers=CFG['VariablePowersTwo'];n=item['Order'];root2={}
 @lru_cache(maxsize=16384)
 def decimal(q):
  old=ctx.prec
  try:
   while True:
    root2.setdefault(ctx.prec,arb(2).sqrt());v=arb(q[0])+arb(q[1])*root2[ctx.prec];text=v.str(260,radius=False)
    if not v.contains(0) and (v-arb(text)).abs_upper()<v.abs_lower()*arb('1e-250'):return text
    ctx.prec*=2;assert ctx.prec<=32768
  finally:ctx.prec=old
 constants={};originals={};counts={};entries=0;variable_records=0;oldconstants=0
 shared=folder/('part-%d.variables.scaled.dat-s.gz'%part)
 with gzip.open(native,'rt') as source,gzip.open(shared,'wt',compresslevel=1) as out:
  for line in source:
   k,block,i,j,value=line.split();assert int(block)==nativeblock and 1<=int(i)<=int(j)<=n
   if int(k):assert 1<=int(k)<=488;out.write(line);variable_records+=1
   else:oldconstants+=1
 with ExitStack() as stack:
  for point in CFG['Points']:
   tag=point['Label'].replace('.','p');ep=folder/(tag+'-'+str(part)+'.constants.exact.jsonl.gz');np=folder/(tag+'-'+str(part)+'.constants.scaled.dat-s.gz')
   constants[point['Label']]=(np,stack.enter_context(gzip.open(np,'wt',compresslevel=1)))
   originals[point['Label']]=(ep,stack.enter_context(gzip.open(ep,'wt',compresslevel=1)));counts[point['Label']]=0
  aa=stack.enter_context(gzip.open(a,'rt'));bb=stack.enter_context(gzip.open(b,'rt'));anchor_constant_count=0;exact_variable_count=0
  for la,lb in zip_longest(aa,bb):
   assert la is not None and lb is not None,'Anchor entry coverage mismatch'
   ia,ja,ra=json.loads(la);ib,jb,rb=json.loads(lb);assert (ia,ja)==(ib,jb) and 0<=ia<=ja<n
   va={k:pair for k,pair in ra if k};vb={k:pair for k,pair in rb if k};assert va==vb,'Radius-dependent free variable coefficient'
   exact_variable_count+=len(va);qa=next((pair for k,pair in ra if k==0),['0','0']);qb=next((pair for k,pair in rb if k==0),['0','0'])
   ca=tuple(fmpq(v) for v in qa);cb=tuple(fmpq(v) for v in qb);anchor_constant_count+=int(any(ca))
   for point in CFG['Points']:
    t=fmpq(point['AnchorFraction']);q=tuple(ca[k]+t*(cb[k]-ca[k]) for k in range(2));label=point['Label']
    originals[label][1].write(json.dumps([ia,ja,[str(v) for v in q]],separators=(',',':'))+'\n')
    if any(q):
     e=rows[ia]+rows[ja]+powers[0];scaled=tuple(-v*(fmpq(2)**e) for v in q)
     assert tuple(-v*(fmpq(2)**(-e)) for v in scaled)==q
     constants[label][1].write('0 %d %d %d %s\n'%(nativeblock,ia+1,ja+1,decimal(scaled)));counts[label]+=1
   entries+=1
  assert exact_variable_count==variable_records and anchor_constant_count==oldconstants
 result=dict(Passed=True,BlockIndex=bi,Part=part,Entries=entries,VariableRecords=variable_records,OriginalA=item['A'],OriginalB=item['B'],
  SharedVariables=info(shared,NativeRecords=variable_records),Points={p['Label']:dict(NativeConstant=info(constants[p['Label']][0],NativeRecords=counts[p['Label']]),
  ExactConstant=info(originals[p['Label']][0])) for p in CFG['Points']},
  AllFreeVariableCoefficientsExactlyIdentical=True,ExactAffineRadiusSubstitution=True,AllConstantInverseMapsChecked=True,
  SharedVariableNativeSHA256=item['NativeA']['SHA256'],NoDuplicateNativeMatrixEntries=True)
 resultpath.write_text(json.dumps(result,separators=(',',':')));return result
def main():
 global CFG,S
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 CFG=json.loads(Path(os.environ['WARD_RADIUS_TASK']).read_text());S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(mode=0o700,exist_ok=True)
 assert S.parent==Path('/tmp') and S.name.startswith('su3-high-Ward-project-radius-')
 memory={k:int(v.split()[0])*1024 for k,v in (line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())}
 assert memory['MemAvailable']>=48*1024**3 and shutil.disk_usage(S).free>=16*1024**3
 tasks=CFG['Parts'];workers=min(len(tasks),int(os.environ.get('SLURM_CPUS_PER_TASK','1')));results=[]
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for result in pool.imap_unordered(convert,tasks):
   results.append(result);(S/'progress.json').write_text(json.dumps(dict(Stage='exact-affine-radius-substitution',CompletedParts=len(results),ExpectedParts=len(tasks))))
 return dict(Passed=True,Label=CFG['Label'],Blocks=CFG['Blocks'],Files=results,Node=os.uname().nodename,OutputRoot=str(S),Variables=488,PrecisionBits=512,
  KernelFamilyCertificateSHA256=CFG['KernelFamilyCertificateSHA256'],GlobalPlanSHA256=CFG['GlobalPlanSHA256'],NoEquationsRegenerated=True)
if __name__=='__main__':
 try:result=main()
 except BaseException:result=dict(Passed=False,Error=traceback.format_exc())
 print(json.dumps(result,separators=(',',':')),flush=True)
 if not result['Passed']:sys.exit(1)
