"""Assemble each owned cone exactly once, then run the native 512-bit solver."""
import base64,gzip,hashlib,json,os,shutil,subprocess,sys,time,traceback,urllib.request
from pathlib import Path
from full_raw_upper_transition_math_v1 import copy_cached_body
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
rank=int(os.environ['SLURM_PROCID']);node=int(os.environ['SLURM_NODEID']);local=int(os.environ['SLURM_LOCALID']);job=os.environ['SLURM_JOB_ID'];point=os.environ['WARD_SDP_POINT']
root=Path('/tmp')/('su3-full-ward-sdp-'+job);root.mkdir(mode=0o700,exist_ok=True)
assert root.stat().st_uid==os.getuid() and not root.is_symlink()
manifest=Path(os.environ['WARD_R4_MANIFEST']);deadline=float('inf')
while not manifest.is_file():
 if local==0:print(json.dumps(dict(Type='sdp-input-wait',Point=point,Node=node,JobID=job)),flush=True)
 assert time.monotonic()<deadline,'Complete native input manifest was not published';time.sleep(15)
top=json.loads(manifest.read_text());assert top['Passed'] and top['All348PhysicalConesAccountedFor']
m=top['Points'][point];assert m['Variables']==488 and m['Blocks']==len(m['Orders']) and m['PrecisionBits']==512
assert int(os.environ['SLURM_NTASKS'])==m['Ranks'] and node==rank//m['RanksPerNode']
inputfile=root/'input.dat-s.gz';ready=root/'input-ready.json';seed=root/'seed';out=root/'out';checkpoint=root/'checkpoint'
if local==0:
 blocks=list(range(m['Blocks']));paths=[f for b in blocks for f in m['Cones'][str(b)]['Points'][point]]
 assert shutil.disk_usage(root).free>sum(f['Bytes'] for f in paths)+16*1024**3,'Insufficient node scratch'
 opener=urllib.request.build_opener(urllib.request.ProxyHandler({}));temp=inputfile.with_suffix('.tmp')
 reused=False;cached=Path('/tmp')/('su3-full-ward-sdp-'+m['SourceLowerJobID'])/'input.dat-s.gz'
 if cached.is_file() and cached.stat().st_uid==os.getuid():
  try:copy_cached_body(cached,temp,m['SourceLowerHeader'],m['Headers'][point],paths);reused=True
  except (OSError,AssertionError):reused=False
 if not reused:
  with temp.open('wb') as stream:
   stream.write(gzip.compress(m['Headers'][point].encode(),compresslevel=1))
   for f in paths:
    start=stream.tell()
    for attempt in range(5):
     stream.seek(start);stream.truncate();digest=hashlib.sha256();size=0
     try:
      with opener.open(f['URL'],timeout=120) as response:
       for data in iter(lambda:response.read(4*1024*1024),b''):stream.write(data);digest.update(data);size+=len(data)
      assert digest.hexdigest()==f['SHA256'] and size==f['Bytes'],'Native fragment transfer was incomplete'
      break
     except Exception:
      if attempt==4:raise
      time.sleep(5)
 temp.replace(inputfile);seed.mkdir(exist_ok=True);out.mkdir(exist_ok=True);checkpoint.mkdir(exist_ok=True)
 from full_raw_r4_balanced_seed_v1 import prepare_seed
 warm_proof=prepare_seed(seed,m,point)
 print(json.dumps(dict(Type='R4-warm-seed-ready',JobID=job,Node=node,Proof=warm_proof)),flush=True)
 ready.write_text(json.dumps(dict(JobID=job,Node=os.uname().nodename,Blocks=blocks,InputBytes=inputfile.stat().st_size,CachedScientificBodyReused=reused,PhysicalObjectiveSign=m['PhysicalObjectiveSign'])))
 print(json.dumps(dict(Type='sdp-node-input-ready',JobID=job,Point=point,Node=node,Blocks=blocks,Input=str(inputfile))),flush=True)
else:
 while not ready.is_file():assert time.monotonic()<deadline;time.sleep(.5)
gate=Path(m['NativeStartupGateDirectory'])/(job+'.json')
while not gate.is_file():time.sleep(.2)
gate_proof=json.loads(gate.read_text());assert gate_proof['JobID']==job and gate_proof['AllNodeInputsReady'] and gate_proof['NodeCount']==m['NodeCount'] and gate_proof['NativeManifestSHA256']==hashlib.sha256(manifest.read_bytes()).hexdigest()
options=['sdpb','--sdpDir',str(inputfile),'--outDir',str(out),'--checkpointDir',str(checkpoint),'--initialCheckpointDir',str(seed),
 '--precision','512','--maxIterations','1000000','--dualityGapThreshold','1e-7','--primalErrorThreshold','1e-30','--dualErrorThreshold','1e-30',
 '--initialMatrixScalePrimal','1','--initialMatrixScaleDual','1','--maxMemory','48G','--maxSharedMemory','8G','--procGranularity',str(m['RanksPerNode']),
 '--verbosity','2','--writeSolution','x,X,Y','--stepLengthReduction','.7','--checkpointInterval','300','--infeasibleCenteringParameter','.3']
command=['env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD',shutil.which('singularity'),'exec','--env',
 'OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,OMPI_MCA_btl_tcp_if_include=12.0.0.0/8,OMPI_MCA_oob_tcp_if_include=12.0.0.0/8',
 '--bind',m['DataRoot']+':'+m['DataRoot'],'--bind',str(root)+':'+str(root),m['Runtime']]+options
if local==0:
 memory={k:int(v.split()[0])*1024 for k,v in (s.split(':',1) for s in Path('/proc/meminfo').read_text().splitlines())}
 assert memory['MemAvailable']>=96*1024**3,'Insufficient actual free RAM for the physical cone model'
 monitor="""import os,subprocess,time
from pathlib import Path
parent=PARENT;job=JOB;low=0
while Path('/proc/'+str(parent)).exists():
 m={k:int(v.split()[0])*1024 for k,v in (s.split(':',1) for s in Path('/proc/meminfo').read_text().splitlines())}
 low=low+1 if m['MemAvailable']<24*1024**3 else 0
 if low>=3:subprocess.run(['/rmprog/slurm/v22.05.7/bin/scancel',job],timeout=15);break
 time.sleep(2)
""".replace('PARENT',str(os.getpid())).replace('JOB',repr(job))
 subprocess.Popen(['/usr/bin/python3','-B','-c',monitor],stdin=subprocess.DEVNULL,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
if rank==0:print(json.dumps(dict(Type='sdp-solver-starting',JobID=job,Point=point,PrecisionBits=512,Ranks=m['Ranks'],Cones=m['Blocks'],Variables=488,TotalPhysicalCones=348,FullInputOnEveryNode=True,PhysicalObjectiveOffset=m['ObjectiveOffsets'][point])),flush=True)
rc=subprocess.call(command)
if local==0:
 from full_raw_audit_snapshot import emit_snapshot
 def snapshot_emit(item):
  raw=(json.dumps(item,separators=(',',':'))+'\n').encode();assert len(raw)<=4096
  assert os.write(sys.stdout.fileno(),raw)==len(raw)
 emit_snapshot(root,point,node,job,rc,snapshot_emit,manifest)
 snapshot_emit(dict(Type='sdp-rank-exit',JobID=job,Point=point,Node=node,ReturnCode=rc,Scratch=str(root)))
sys.exit(rc)
