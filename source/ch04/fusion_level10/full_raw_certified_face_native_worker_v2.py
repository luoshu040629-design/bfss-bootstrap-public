"""Run the 512-bit certified-face trial and hold its allocation for archiving."""
import gzip,hashlib,json,os,shutil,subprocess,sys,time,urllib.request
from pathlib import Path
def digest(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for data in iter(lambda:stream.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def emit(item):
 raw=(json.dumps(item,separators=(',',':'))+'\n').encode();assert len(raw)<=4096;assert os.write(sys.stdout.fileno(),raw)==len(raw)
def relay():
 from full_raw_audit_snapshot import emit_snapshot
 root=Path(sys.argv[2]);point=sys.argv[3];node=int(sys.argv[4]);job=sys.argv[5];manifest=Path(sys.argv[6]);status=json.loads((root/'native-return.json').read_text());assert status['JobID']==job and status['Node']==node
 emit_snapshot(root,point,node,job,status['ReturnCode'],emit,manifest)
def main():
 rank=int(os.environ['SLURM_PROCID']);node=int(os.environ['SLURM_NODEID']);local=int(os.environ['SLURM_LOCALID']);job=os.environ['SLURM_JOB_ID'];point=os.environ['WARD_SDP_POINT'];manifest=Path(os.environ['WARD_FACE_NATIVE_MANIFEST']);top=json.loads(manifest.read_text());m=top['Points'][point];assert top['Passed'] and m['Variables']==486 and m['Blocks']==348 and m['PrecisionBits']==512
 assert int(os.environ['SLURM_NTASKS'])==m['Ranks'] and node==rank//m['RanksPerNode'];root=Path('/tmp')/('su3-full-ward-sdp-'+job);root.mkdir(mode=0o700,exist_ok=True);assert root.stat().st_uid==os.getuid() and not root.is_symlink();inputfile=root/'input.dat-s.gz';ready=root/'input-ready.json';seed=root/'seed';out=root/'out';checkpoint=root/'checkpoint';opener=urllib.request.build_opener(urllib.request.ProxyHandler({}))
 def fetch(record,dest):
  if dest.exists():assert digest(dest)==record['SHA256'];return
  for attempt in range(5):
   temporary=dest.with_name(dest.name+'.transfer')
   try:
    h=hashlib.sha256();size=0
    with opener.open(record['URL'],timeout=120) as response,temporary.open('wb') as stream:
     for data in iter(lambda:response.read(4*1024**2),b''):stream.write(data);h.update(data);size+=len(data)
    assert h.hexdigest()==record['SHA256'] and size==record['Bytes'];temporary.replace(dest);return
   except Exception:
    if attempt==4:raise
    time.sleep(3)
 if local==0:
  paths=[f for b in range(348) for f in m['Cones'][str(b)]['Points'][point]];assert shutil.disk_usage(root).free>2*sum(r['Bytes'] for r in paths)+20*1024**3
  with inputfile.open('wb') as stream:
   stream.write(gzip.compress(m['Headers'][point].encode(),compresslevel=1,mtime=0))
   for index,record in enumerate(paths):
    path=root/('fragment-%04d.gz'%index);fetch(record,path)
    with path.open('rb') as source:
     for data in iter(lambda:source.read(4*1024**2),b''):stream.write(data)
  seed.mkdir(exist_ok=True);out.mkdir(exist_ok=True);checkpoint.mkdir(exist_ok=True);seeds=json.loads(Path(m['SeedFilesManifest']).read_text());assert digest(m['SeedFilesManifest'])==m['SeedFilesManifestSHA256'] and seeds['Passed'] and seeds['ExactUnregularized486AdjointReplayPassed']
  assert digest(seeds['NativeVector'])==seeds['NativeVectorSHA256'];shutil.copyfile(seeds['NativeVector'],seed/'x.txt')
  for bi in range(348):
   for kind in ['X','Y']:
    record=seeds['Files'][str(bi)][kind];packed=root/('%s-%03d.seed.gz'%(kind,bi));fetch(record,packed);path=seed/(kind+'_matrix_'+str(bi)+'.txt')
    with gzip.open(packed,'rb') as source,path.open('wb') as stream:shutil.copyfileobj(source,stream,4*1024**2)
    with path.open() as stream:assert list(map(int,stream.readline().split()))==[m['Orders'][bi]]*2
  (seed/'block_timings').write_text('\n'.join(str(n*n*n) for n in m['Orders'])+'\n');proof=dict(JobID=job,Node=node,NodeName=os.uname().nodename,InputSHA256=digest(inputfile),NativeManifestSHA256=digest(manifest),SeedFilesManifestSHA256=m['SeedFilesManifestSHA256'],Full348ConesOnEveryNode=True,Variables=486,PrecisionBits=512);ready.write_text(json.dumps(proof));emit(dict(Type='face-node-input-ready',**proof))
 else:
  while not ready.exists():time.sleep(.5)
 gate=Path(m['NativeStartupGateDirectory'])/(job+'.json')
 while not gate.exists():time.sleep(.2)
 proof=json.loads(gate.read_text());assert proof['NativeManifestSHA256']==digest(manifest) and proof['AllNodeInputsReady']
 if local==0:
  memory={k:int(v.split()[0])*1024 for k,v in (s.split(':',1) for s in Path('/proc/meminfo').read_text().splitlines())};assert memory['MemAvailable']>=96*1024**3,'Actual free RAM below native start guard'
  monitor='''import json,os,subprocess,time
from pathlib import Path
parent=PARENT;job=JOB;root=Path(ROOT);low=0
while Path('/proc/'+str(parent)).exists():
 m={k:int(v.split()[0])*1024 for k,v in (s.split(':',1) for s in Path('/proc/meminfo').read_text().splitlines())};low=low+1 if m['MemAvailable']<24*1024**3 else 0
 if low>=3:
  item=dict(Type='face-memory-guard-trigger',JobID=job,NodeName=os.uname().nodename,MemAvailable=m['MemAvailable'],Threshold=24*1024**3);(root/'memory-guard-trigger.json').write_text(json.dumps(item));os.write(1,(json.dumps(item)+'\\n').encode());subprocess.run(['/rmprog/slurm/v22.05.7/bin/scancel',job],timeout=15);break
 time.sleep(2)
'''.replace('PARENT',str(os.getpid())).replace('JOB',repr(job)).replace('ROOT',repr(str(root)))
  subprocess.Popen(['/usr/bin/python3','-B','-c',monitor],stdin=subprocess.DEVNULL)
 options=['sdpb','--sdpDir',str(inputfile),'--outDir',str(out),'--checkpointDir',str(checkpoint),'--initialCheckpointDir',str(seed),'--precision','512','--maxIterations','1000000','--dualityGapThreshold','1e-7','--primalErrorThreshold','1e-30','--dualErrorThreshold','1e-30','--initialMatrixScalePrimal','1','--initialMatrixScaleDual','1','--maxMemory','48G','--maxSharedMemory','8G','--procGranularity',str(m['RanksPerNode']),'--verbosity','2','--writeSolution','x,X,Y','--stepLengthReduction','.7','--checkpointInterval','300','--infeasibleCenteringParameter','.3']
 command=['env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD',shutil.which('singularity'),'exec','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,OMPI_MCA_btl_tcp_if_include=12.0.0.0/8,OMPI_MCA_oob_tcp_if_include=12.0.0.0/8','--bind',m['DataRoot']+':'+m['DataRoot'],'--bind',str(root)+':'+str(root),m['Runtime']]+options
 if rank==0:emit(dict(Type='face-native-starting',JobID=job,Point=point,Variables=486,PrecisionBits=512,Cones=348,Ranks=m['Ranks'],CertifiedExposedDimensions=78))
 rc=subprocess.call(command)
 if local==0:
  status=dict(Type='face-native-returned',JobID=job,Point=point,Node=node,NodeName=os.uname().nodename,ReturnCode=rc);(root/'native-return.json').write_text(json.dumps(status));emit(status)
 release=Path(m['NativeStartupGateDirectory'])/(job+'-terminal-archived.json')
 while not release.exists():time.sleep(.5)
 assert json.loads(release.read_text())['NativeManifestSHA256']==digest(manifest);sys.exit(rc)
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='relay':relay()
 else:main()
