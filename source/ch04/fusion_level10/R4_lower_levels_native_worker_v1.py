"""Run one low-level native job and retain allocation until its full archive is verified."""
import base64,gzip,hashlib,json,os,shutil,subprocess,sys,tarfile,threading,time,traceback
from pathlib import Path
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def emit(kind,**data):print(json.dumps(dict(Type=kind,**data),separators=(',',':')),flush=True)
def available():return int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))*1024
def save(path,data):
 p=Path(path);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data,separators=(',',':')));t.replace(p)
def iterations(path):
 if not path.is_file():return []
 text=path.read_text();i=text.find('[')+1;decoder=json.JSONDecoder();rows=[]
 if not i:return []
 while i<len(text):
  while i<len(text) and text[i] in ' \t\r\n,':i+=1
  if i==len(text) or text[i]==']':break
  try:r,i=decoder.raw_decode(text,i)
  except ValueError:break
  if isinstance(r,dict) and 'iteration' in r:rows.append(r)
 return rows
def main():
 specpath=Path(os.environ['WARD_LOWER_NATIVE_TASK']);spec=json.loads(specpath.read_text());manifest=Path(spec['NativeManifest']);assert sha(manifest)==spec['NativeManifestSHA256'];top=json.loads(manifest.read_text());level=top['Levels'][str(spec['Level'])];rank=int(os.environ['SLURM_PROCID']);local=int(os.environ['SLURM_LOCALID']);job=os.environ['SLURM_JOB_ID'];assert int(os.environ['SLURM_NTASKS'])==spec['Ranks'];root=Path('/tmp')/('su3-low-complete-'+job);root.mkdir(mode=0o700,exist_ok=True);ready=root/'input-ready.json';globalcase=spec['Kind'] in ['xmin','xmax'];count=level['GlobalVariables'] if globalcase else level['Variables'];inputfile=root/'input.dat-s.gz';out=root/'out';checkpoint=root/'checkpoint';gate=specpath.parent/(spec['Key']+'-terminal-archived.json')
 if local==0:
  assert available()>=spec['ActualStartMemoryBytes'];assert shutil.disk_usage(root).free>=4*1024**3;assert root.stat().st_uid==os.getuid() and not root.is_symlink();kinds=['variables','radius','base'] if globalcase else ['variables',spec['Point']]
  with inputfile.open('wb') as dst:
   dst.write(gzip.compress(level['R4Headers'][spec['Point']][spec['Kind']].encode(),compresslevel=1,mtime=0))
   for kind in kinds:
    rec=level['Files'][kind];path=manifest.parent/rec['Path'];assert sha(path)==rec['SHA256']
    with path.open('rb') as src:shutil.copyfileobj(src,dst,4*1024**2)
  out.mkdir(exist_ok=True);checkpoint.mkdir(exist_ok=True);proof=dict(JobID=job,Key=spec['Key'],Level=spec['Level'],Point=spec['Point'],Kind=spec['Kind'],Variables=count,Blocks=level['Blocks'],Ranks=spec['Ranks'],PrecisionBits=512,InputSHA256=sha(inputfile),NativeManifestSHA256=spec['NativeManifestSHA256']);save(ready,proof);emit('low-native-input-ready',**proof)
 else:
  while not ready.is_file():time.sleep(.1)
 stop=threading.Event()
 def monitor():
  low=0
  while not stop.wait(10):
   mem=available();low=low+1 if mem<spec['ActualMemoryReserveBytes'] else 0;rows=iterations(out/'iterations.json');last=rows[-1] if rows else None
   item=dict(JobID=job,Key=spec['Key'],Level=spec['Level'],AvailableRAM=mem)
   if last:item['Iteration']={k:str(v)[:190] for k,v in last.items() if k in ['iteration','iter_time','P-obj','D-obj','gap','P-err','D-err','P-step','D-step']}
   emit('low-native-progress',**item)
   if low>=3:
    save(root/'memory-guard-trigger.json',item);subprocess.run(['/rmprog/slurm/v22.05.7/bin/scancel',job],timeout=15);return
 thread=None
 if local==0:thread=threading.Thread(target=monitor,daemon=True);thread.start();emit('low-native-starting',JobID=job,Key=spec['Key'],Variables=count,Blocks=level['Blocks'],PrecisionBits=512)
 options=['sdpb','--sdpDir',str(inputfile),'--outDir',str(out),'--checkpointDir',str(checkpoint),'--precision','512','--maxIterations','1000000','--dualityGapThreshold','1e-7','--primalErrorThreshold','1e-30','--dualErrorThreshold','1e-30','--initialMatrixScalePrimal','100','--initialMatrixScaleDual','100','--maxMemory',('8G' if spec['Level']==9 else '4G'),'--maxSharedMemory','2G','--procGranularity',str(spec['Ranks']),'--verbosity','2','--writeSolution','x,X,Y','--stepLengthReduction','.7','--checkpointInterval','60','--infeasibleCenteringParameter','.3']
 command=['env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD',shutil.which('singularity'),'exec','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,OMPI_MCA_btl_tcp_if_include=12.0.0.0/8,OMPI_MCA_oob_tcp_if_include=12.0.0.0/8','--bind',top['DataRoot']+':'+top['DataRoot'],'--bind',str(root)+':'+str(root),top['Runtime']]+options;rc=subprocess.call(command)
 if local==0:
  stop.set();thread.join(timeout=12);rows=iterations(out/'iterations.json');last=rows[-1] if rows else None;status=dict(JobID=job,Key=spec['Key'],ReturnCode=rc,LastIteration=last,NativeManifestSHA256=spec['NativeManifestSHA256'],PhysicalObjectiveSign=(-1 if spec['Kind'] in ['Kupper','xmax','R4upper'] else 1),PhysicalBoundCertified=False);save(root/'native-return.json',status);emit('low-native-returned',**status)
  files=[dict(Path=str(p.relative_to(root)),SHA256=sha(p),Bytes=p.stat().st_size) for p in sorted(root.rglob('*')) if p.is_file()];save(root/'archive-members.json',dict(Passed=True,Files=files));archive=root.with_suffix('.tar.gz')
  with tarfile.open(archive,'w:gz',compresslevel=1) as tf:
   for p in sorted(root.rglob('*')):
    if p.is_file():tf.add(p,arcname=str(p.relative_to(root)),recursive=False)
  with archive.open('rb') as f:
   offset=0
   for data in iter(lambda:f.read(128*1024),b''):
    emit('low-native-archive-chunk',Offset=offset,Data=base64.b64encode(data).decode('ascii'),SHA256=hashlib.sha256(data).hexdigest());offset+=len(data)
  emit('low-native-complete',JobID=job,Key=spec['Key'],ReturnCode=rc,ArchiveBytes=archive.stat().st_size,ArchiveSHA256=sha(archive),NativeManifestSHA256=spec['NativeManifestSHA256'],PhysicalBoundCertified=False)
 while not gate.is_file():time.sleep(.2)
 receipt=json.loads(gate.read_text());assert receipt['AllMembersSHA256Verified'] and receipt['NativeManifestSHA256']==spec['NativeManifestSHA256'];sys.exit(rc)
if __name__=='__main__':
 try:main()
 except Exception:emit('low-native-error',Error=traceback.format_exc(),NoOtherScientificJobChanged=True);raise
