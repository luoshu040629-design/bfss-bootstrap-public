"""Reconstruct all remaining original moment Grams at an immutable live x."""
import gzip,hashlib,json,os,shutil,struct,sys,time,traceback,urllib.request
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
from flint import fmpq,fmpq_mat,ctx,arb
from high_ward_active_pencil import NativeQuadratic
from full_raw_original_audit_math import interval_psd
Q=NativeQuadratic(fmpq);ctx.prec=1536;ctx.threads=1
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def emit(d):
 raw=(json.dumps(d,separators=(',',':'))+'\n').encode();assert len(raw)<=4096;assert os.write(sys.stdout.fileno(),raw)==len(raw)
def safe_memory():
 memory={k:int(v.split()[0])*1024 for k,v in (line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())}
 assert memory['MemAvailable']>=24*1024**3,'Live Gram audit RAM guard; native solver left untouched'
def download(rec,folder,part):
 target=Path(rec.get('Path','/no-local-live-moment-cache'))
 if target.is_file():assert sha(target)==rec['SHA256'];return target
 target=folder/('source-%d.exact.jsonl.gz'%part)
 if target.is_file():assert sha(target)==rec['SHA256'];return target
 opener=urllib.request.build_opener(urllib.request.ProxyHandler({}));temp=target.with_suffix('.partial')
 for attempt in range(5):
  try:
   with opener.open(rec['URL'],timeout=120) as response:
    length=int(response.headers['Content-Length']);assert shutil.disk_usage(folder).free>length+4*1024**3
    with temp.open('wb') as out:
     for data in iter(lambda:response.read(4*1024**2),b''):out.write(data)
   assert temp.stat().st_size==length and sha(temp)==rec['SHA256'];temp.replace(target);return target
  except Exception:
   if attempt==4:raise
   time.sleep(2)
def gram_replay(paths,n,values):
 gram=[[Q.ZERO]*n for _ in range(n)];batch=[];seen=set();checks=0;records=0
 vector=fmpq_mat(len(values),1)
 for k,q in enumerate(values):vector[k,0]=q
 def flush():
  nonlocal checks,records
  ma=fmpq_mat(len(batch),len(values));mb=fmpq_mat(len(batch),len(values))
  for r,(i,j,row) in enumerate(batch):
   keys=set()
   for k,qraw in row:
    assert 0<=k<len(values) and k not in keys;keys.add(k);a,b=Q.parse(qraw);ma[r,k]=a;mb[r,k]=b;records+=1
  a=ma*vector;b=mb*vector
  for r,(i,j,row) in enumerate(batch):
   q=(a[r,0],b[r,0]);gram[i][j]=gram[j][i]=q
   if checks<2:
    check=Q.ZERO
    for k,qraw in row:check=Q.add(check,Q.scale(Q.parse(qraw),values[k]))
    assert q==check;checks+=1
  batch.clear();safe_memory()
 for path in paths:
  with gzip.open(path,'rt') as stream:
   for line in stream:
    i,j,row=json.loads(line);assert 0<=i<=j<n and (i,j) not in seen;seen.add((i,j));batch.append((i,j,row))
    if len(batch)==32:flush()
 if batch:flush()
 return gram,records,checks
def main():
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 os.nice(10)
 cfg=read(sys.argv[1]);cap=read(cfg['Capture']);assert sha(cfg['Capture'])==cfg['CaptureSHA256']
 assert sha(cfg['NativeManifest'])==cap['InputManifestSHA256'];top=read(cfg['NativeManifest']);point=cap['Point'];m=top['Points'][point]
 assert sha(m['GlobalScalingPlanPath'])==cap['GlobalPlanSHA256'];plan=read(m['GlobalScalingPlanPath']);p=plan['Points'][point]
 assert len(p['VariablePowersTwo'])==489 and p['VariablePowersTwo'][0]==0
 raw=Path(cap['VectorPath']).read_bytes();assert len(raw)==44912 and hashlib.sha256(raw).hexdigest()==cap['VectorSHA256'] and struct.unpack_from('<qq',raw)==(488,1)
 scaled=[]
 for k in range(488):
  offset=16+92*k;size,exponent=struct.unpack_from('<iq',raw,offset);count=abs(size);assert count<=10
  limbs=int.from_bytes(raw[offset+12:offset+12+8*count],'little');assert size==0 or limbs>>(64*(count-1))
  v=fmpq(limbs)*(fmpq(2)**(64*(exponent-count))) if size else fmpq(0);scaled.append(-v if size<0 else v)
 values=[fmpq(1)]+[v*(fmpq(2)**p['VariablePowersTwo'][k+1]) for k,v in enumerate(scaled)]
 root=Path('/tmp')/('su3-high-Ward-live-moment-'+point.replace('.','p')+'-g'+str(cap['Generation'])+'-'+str(os.environ['SLURM_JOB_ID'])+'-'+os.uname().nodename)
 root.mkdir(mode=0o700,exist_ok=True);safe_memory();assert shutil.disk_usage(root).free>=4*1024**3
 for bi in cfg['Blocks']:
  b=p['Blocks'][bi];assert b['BlockIndex']==bi and b['Order']>4;n=b['Order'];folder=root/('block-%03d'%bi);folder.mkdir(exist_ok=True)
  resultpath=folder/'result.json'
  if resultpath.is_file():
   result=read(resultpath);assert result['VectorSHA256']==cap['VectorSHA256'];emit(dict(Type='live-original-moment-block',Result=result));continue
  paths=[];sources=[]
  for rec in sorted(m['OriginalExactPencils'][str(bi)],key=lambda rec:rec['Part']):
   part=rec['Part'];expected=b['ExactParts'][part];assert expected['SHA256']==rec['SHA256'];full=dict(rec,Path=expected['Path'])
   path=download(full,folder,part);paths.append(path);sources.append(dict(Part=part,SHA256=rec['SHA256']))
  emit(dict(Type='live-moment-progress',Point=point,Block=bi,Stage='exact-original-pencil-replay',Order=n))
  gram,records,checks=gram_replay(paths,n,values)
  congruent=[[Q.scale(gram[i][j],fmpq(2)**(b['RowPowersTwo'][i]+b['RowPowersTwo'][j])) for j in range(n)] for i in range(n)]
  psd=interval_psd(congruent,Q)
  result=dict(Passed=True,Point=point,Block=bi,Order=n,Generation=cap['Generation'],VectorSHA256=cap['VectorSHA256'],
   InputManifestSHA256=cap['InputManifestSHA256'],GlobalPlanSHA256=cap['GlobalPlanSHA256'],PSD=psd,
   OriginalParts=sources,ExactCoefficientRecords=records,NativeBatchedScalarReferenceChecks=checks,
   OriginalCoordinateReconstruction=True,PositiveDExactCongruenceUsed=True,LiveCheckpointNotTerminal=True,PhysicalBoundCertified=False)
  resultpath.write_text(json.dumps(result));emit(dict(Type='live-original-moment-block',Result=result))
 emit(dict(Type='live-original-moment-shard-complete',Passed=True,Point=point,Generation=cap['Generation'],Blocks=cfg['Blocks'],IndependentSlurmJobCreated=False))
if __name__=='__main__':
 try:main()
 except BaseException:emit(dict(Type='live-original-moment-error',Error=traceback.format_exc()[-3000:],NativeSolverUntouched=True));raise
