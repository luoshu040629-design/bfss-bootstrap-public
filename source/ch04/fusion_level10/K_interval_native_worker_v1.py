"""Run each new fixed-radius K objective, retaining its allocation for full archival."""
import gzip,hashlib,json,os,shutil,subprocess,sys,threading,time,urllib.request
from pathlib import Path
from K_interval_runtime_v1 import read,save,sha,iterations,B
def emit(kind,**data):print(json.dumps(dict(Type=kind,**data),separators=(',',':')),flush=True)
def memory():return int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))*1024
def main():
 manifest=Path(os.environ['WARD_K_NATIVE_MANIFEST']);top=read(manifest);point=os.environ['WARD_SDP_POINT'];m=top['Points'][point];rank=int(os.environ['SLURM_PROCID']);node=int(os.environ['SLURM_NODEID']);local=int(os.environ['SLURM_LOCALID']);job=os.environ['SLURM_JOB_ID'];root=Path('/tmp')/('su3-K-interval-'+job);root.mkdir(mode=0o700,exist_ok=True)
 assert root.stat().st_uid==os.getuid() and not root.is_symlink();assert top['Passed'] and m['Variables']==488 and m['Blocks']==348 and m['PrecisionBits']==512;assert int(os.environ['SLURM_NTASKS'])==m['Ranks'] and node==rank//m['RanksPerNode'];inputfile=root/'input.dat-s.gz';ready=root/'input-ready.json';seed=root/'seed';out=root/'out';checkpoint=root/'checkpoint';gates=Path(m['NativeStartupGateDirectory']);manifestsha=sha(manifest)
 if local==0:
  assert memory()>=96*1024**3,'Actual start RAM below 96 GiB';files=[f for b in range(348) for f in m['Cones'][str(b)]['Points'][point]];assert shutil.disk_usage(root).free>sum(f['Bytes'] for f in files)+20*1024**3;opener=urllib.request.build_opener(urllib.request.ProxyHandler({}));temp=inputfile.with_suffix('.partial')
  with temp.open('wb') as stream:
   stream.write(gzip.compress(m['Headers'][point].encode(),compresslevel=1,mtime=0))
   for index,f in enumerate(files):
    start=stream.tell()
    for attempt in range(5):
     stream.seek(start);stream.truncate();digest=hashlib.sha256();size=0
     try:
      with opener.open(f['URL'],timeout=120) as response:
       for data in iter(lambda:response.read(4*1024**2),b''):stream.write(data);digest.update(data);size+=len(data)
      assert digest.hexdigest()==f['SHA256'] and size==f['Bytes'];break
     except Exception:
      if attempt==4:raise
      time.sleep(3)
    if index%100==0:emit('K-input-progress',JobID=job,Point=point,Node=node,CompletedFragments=index+1,TotalFragments=len(files))
  temp.replace(inputfile)
  for p in [seed,out,checkpoint]:p.mkdir(exist_ok=True)
  (seed/'x.txt').write_text('488 1\n'+'0\n'*488);(seed/'block_timings').write_text('\n'.join(str(n**3) for n in m['Orders'])+'\n')
  for b,n in enumerate(m['Orders']):
   identity=str(n)+' '+str(n)+'\n'+'\n'.join(' '.join('1' if i==j else '0' for j in range(n)) for i in range(n))+'\n'
   for kind in ['X','Y']:(seed/(kind+'_matrix_'+str(b)+'.txt')).write_text(identity)
  item=dict(JobID=job,Point=point,Node=node,NodeName=os.uname().nodename,InputSHA256=sha(inputfile),NativeManifestSHA256=manifestsha,Cones=348,Variables=488,PrecisionBits=512);save(ready,item);emit('K-node-input-ready',**item)
 else:
  while not ready.is_file():time.sleep(.2)
 gate=gates/(job+'.json')
 while not gate.is_file():time.sleep(.2)
 assert read(gate)['NativeManifestSHA256']==manifestsha and read(gate)['AllNodeInputsReady'];stop=threading.Event()
 def monitor():
  low=0;ticks=0
  while not stop.wait(2):
   mem=memory();low=low+1 if mem<24*1024**3 else 0;ticks+=1
   if low>=3:save(root/'memory-guard-trigger.json',dict(JobID=job,MemAvailable=mem));subprocess.run([B+'scancel',job],timeout=15);return
   if node==0 and ticks%15==0:
    rows=iterations(out/'iterations.json')
    if rows:emit('K-native-progress',JobID=job,Point=point,Sense=m['Sense'],Node=node,Iteration={k:str(v)[:190] for k,v in rows[-1].items() if k in ['iteration','iter_time','P-obj','D-obj','gap','P-err','D-err','P-step','D-step']})
 thread=None
 if local==0:
  assert memory()>=96*1024**3,'Actual RAM below native start guard';thread=threading.Thread(target=monitor,daemon=True);thread.start()
 options=['sdpb','--sdpDir',str(inputfile),'--outDir',str(out),'--checkpointDir',str(checkpoint),'--initialCheckpointDir',str(seed),'--precision','512','--maxIterations','1000000','--dualityGapThreshold','1e-7','--primalErrorThreshold','1e-30','--dualErrorThreshold','1e-30','--initialMatrixScalePrimal','1','--initialMatrixScaleDual','1','--maxMemory','48G','--maxSharedMemory','8G','--procGranularity',str(m['RanksPerNode']),'--verbosity','2','--writeSolution','x,X,Y','--stepLengthReduction','.7','--checkpointInterval','300','--infeasibleCenteringParameter','.3']
 command=['env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD',shutil.which('singularity'),'exec','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,OMPI_MCA_btl_tcp_if_include=12.0.0.0/8,OMPI_MCA_oob_tcp_if_include=12.0.0.0/8','--bind',m['DataRoot']+':'+m['DataRoot'],'--bind',str(root)+':'+str(root),m['Runtime']]+options
 if rank==0:emit('K-native-starting',JobID=job,Point=point,Sense=m['Sense'],Ranks=m['Ranks'],Nodes=m['NodeCount'],Variables=488,PrecisionBits=512)
 rc=subprocess.call(command)
 if local==0:
  stop.set();thread.join(timeout=3);rows=iterations(out/'iterations.json');last=rows[-1] if rows else None;status=dict(JobID=job,Point=point,Sense=m['Sense'],Node=node,NodeName=os.uname().nodename,ReturnCode=rc,LastIteration=last,NativeManifestSHA256=manifestsha);save(root/'native-return.json',status);emit('K-native-returned',**{k:v for k,v in status.items() if k!='LastIteration'})
 release=gates/(job+'-terminal-archived.json')
 while not release.is_file():time.sleep(.5)
 assert read(release)['NativeManifestSHA256']==manifestsha and read(release)['AllMembersSHA256Verified'];sys.exit(rc)
if __name__=='__main__':main()
