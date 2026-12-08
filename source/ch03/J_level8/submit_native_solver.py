"""Submit the next, 16-rank SDPB stage after an exact face preparation job."""
import fcntl
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

B='/rmprog/slurm/v22.05.7/bin/'
PY='/home/yangzhenb/WORK/bfss-gmp-multicore-20261020/bfss-gmp-multicore/.conda-env-py311/bin/python'


def save(path,value):
    temp=path.with_name(path.name+'.'+str(os.getpid())+'.tmp');temp.write_text(json.dumps(value,indent=2));temp.replace(path)


def submit(root,lane,dependency):
    cfg=json.loads((lane/'lane-config.json').read_text());t=cfg['points'][0]['time']
    control=root/('native-solver-t'+t.replace('/','d'));control.mkdir(exist_ok=True)
    with (root/'native-solver-submission.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        receipt=control/'submission.json'
        if receipt.exists():return json.loads(receipt.read_text())
        for name in ('native_cache_pipeline.py',):shutil.copy2(root/name,control/name)
        shutil.copy2(lane/'cluster_runtime.py',control/'cluster_runtime.py')
        save(control/'native-cache-config.json',dict(lane=str(lane)))
        candidates=[];allstats={}
        for line in subprocess.check_output([B+'sinfo','-N','-h','-p','cnall','-o','%N|%t|%C|%e'],text=True,timeout=30).splitlines():
            f=line.split('|')
            if len(f)!=4 or f[1] not in ('idle','mix'):continue
            try:free,ram=int(f[2].split('/')[1]),int(f[3])
            except ValueError:continue
            allstats[f[0]]=(free,ram)
            if free>=16 and ram>=160000:candidates.append((f[1]=='idle',ram,f[0]))
        existing=json.loads((root/'native-solver-submissions.json').read_text()) if (root/'native-solver-submissions.json').exists() else []
        occupied={r['Node'] for r in existing if r.get('Node')}
        choices=[v for v in candidates if v[2] not in occupied] or candidates
        node=max(choices)[2] if choices else None
        current=os.environ.get('SLURMD_NODENAME') or os.environ.get('SLURM_NODELIST')
        if node is None and current in allstats:
            free,ram=allstats[current]
            if free+int(os.environ.get('SLURM_CPUS_PER_TASK','8'))>=16 and ram>=128000:node=current
        env=(lane/'run.sh').read_text().split('exec ')[0]
        script=control/'run.sh';script.write_text(env+'export BFSS_MEMORY_BUDGET_GIB=144 BFSS_SDPB_RANKS=16 BFSS_GEOMETRY_WORKERS=8\nexec '+PY+' -u '+str(control/'native_cache_pipeline.py')+' '+str(control)+'\n')
        args=[B+'sbatch','--parsable','--partition=cnall','--nodes=1','--ntasks=1','--cpus-per-task=16','--mem=1M','--time=24:00:00',
              '--chdir='+str(control),'--job-name=bfss-J139-SDPB-t'+t.replace('/','d'),
              '--output='+str(control/'slurm-%j.out'),'--error='+str(control/'slurm-%j.err')]
        if dependency:args.append('--dependency=afterok:'+str(dependency))
        if node:args.append('--nodelist='+node)
        result=subprocess.run(args+[str(script)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,timeout=30);assert result.returncode==0,result.stderr
        rec=dict(JobID=result.stdout.strip().split(';')[0],Directory=str(control),Node=node,CPUs=16,time=t,level=8,
                 source_lane=str(lane),afterok=dependency,submitted=time.time(),same_immutable_native_problem=True)
        save(receipt,rec);existing.append(rec);save(root/'native-solver-submissions.json',existing)
        return rec


if __name__=='__main__':
    import sys
    print(json.dumps(submit(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3] if len(sys.argv)>3 else None)))
