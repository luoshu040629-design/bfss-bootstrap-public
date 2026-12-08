"""Analytic packing check, complete preparation, then both SDPB endpoints."""
import json,os,re,signal,subprocess,sys,time,traceback
from pathlib import Path
RUN=Path(sys.argv[1]).resolve();START=time.time();os.chdir(RUN);MEMORY_BUDGET=int(os.environ.get('BFSS_MEMORY_BUDGET_GIB','144'))
def save(name,value):
    p=RUN/name;p.parent.mkdir(exist_ok=True,parents=True);t=p.with_name(p.name+'.'+str(os.getpid())+'.'+str(time.time_ns())+'.tmp');t.write_text(json.dumps(value,indent=2));t.replace(p)
def status(stage,**kw):save('driver-progress.json',dict(stage=stage,elapsed_seconds=time.time()-START,**kw))
def child_run(command,log,seconds=43200):
    log_path=RUN/log
    if log_path.is_file():
        history=RUN/'history';history.mkdir(exist_ok=True);log_path.replace(history/(str(time.time_ns())+'-'+log.replace('/','-')))
    with log_path.open('w') as out:
        job=subprocess.Popen(command,stdout=out,stderr=subprocess.STDOUT,start_new_session=True);start=time.time()
        while job.poll() is None:
            if (RUN/'stop-request.json').exists() or time.time()-start>seconds:
                os.killpg(job.pid,signal.SIGTERM);job.wait(timeout=15);raise RuntimeError('Owned job stopped by request or time budget')
            table={}
            for p in Path('/proc').iterdir():
                if not p.name.isdigit():continue
                try:
                    s=(p/'stat').read_text().split();table[int(p.name)]=(int(s[3]),p)
                except (OSError,ValueError,IndexError):pass
            descendants={job.pid}
            for _ in range(20):
                more={pid for pid,(parent,_) in table.items() if parent in descendants};old=len(descendants);descendants|=more
                if len(descendants)==old:break
            rss=0;pss=0;pss_available=True
            for pid in descendants:
                try:
                    for line in (Path('/proc')/str(pid)/'status').read_text().splitlines():
                        if line.startswith('VmRSS:'):rss+=int(line.split()[1])*1024
                except OSError:pass
                try:
                    folder=Path('/proc')/str(pid);rollup=folder/'smaps_rollup'
                    source=rollup if rollup.exists() else folder/'smaps'
                    for line in source.read_text().splitlines():
                        if line.startswith('Pss:'):pss+=int(line.split()[1])*1024
                except OSError:
                    if (Path('/proc')/str(pid)).exists():pss_available=False
            memory=dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())
            available=int(memory['MemAvailable'].split()[0])*1024
            footprint=pss if pss_available else rss
            save('resource-live.json',dict(pid=job.pid,command=command,rss_sum_bytes=rss,pss_sum_bytes=pss if pss_available else None,owned_memory_budget_GiB=MEMORY_BUDGET,host_available_bytes=available,seconds=time.time()-start))
            if footprint>MEMORY_BUDGET*2**30 or available<8*2**30:
                os.killpg(job.pid,signal.SIGTERM);job.wait(timeout=15);raise MemoryError('Owned memory guard triggered: process footprint > '+str(MEMORY_BUDGET)+' GiB or host available < 8 GiB')
            time.sleep(5)
        if job.returncode:raise RuntimeError('Process failed: '+str((command,job.returncode)))
def mpi(sdp,out,ck,precision,iterations,threshold):
    return ['/usr/bin/singularity','exec','--cleanenv','--bind','/WORK:/WORK,/home:/home','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1',os.environ['BFSS_SDPB_IMAGE'],'mpirun','--oversubscribe','--bind-to','none','-np',os.environ.get('BFSS_SDPB_RANKS','16'),'sdpb','--sdpDir',str(sdp),'--outDir',str(out),'--checkpointDir',str(ck),'--precision',str(precision),'--maxIterations',str(iterations),'--dualityGapThreshold',threshold,'--primalErrorThreshold',threshold,'--dualErrorThreshold',threshold,'--checkpointInterval','300','--maxSharedMemory',os.environ.get('BFSS_SHARED_MEMORY','2G'),'--initialMatrixScalePrimal','100','--initialMatrixScaleDual','100','--writeSolution','x,y,X']

def read_vector(path):
    import gmpy2 as g
    words=path.read_text().split();rows,cols=map(int,words[:2]);values=list(map(g.mpfr,words[2:]));assert len(values)==rows*cols;return values
