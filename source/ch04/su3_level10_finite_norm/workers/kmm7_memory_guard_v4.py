"""Coordinate low-memory cancellation locally so only one newest job yields."""
import argparse,fcntl,json,os,subprocess,time
from pathlib import Path

def save(path,value):
 tmp=path.with_name(path.name+'.%d.tmp'%os.getpid());tmp.write_text(json.dumps(value));tmp.replace(path)

def live(record):
 p=Path('/proc')/str(record['ParentPID'])
 try:
  if p.stat().st_uid!=os.getuid():return False
  if record['SolveFolder'].encode() in (p/'cmdline').read_bytes():return True
  env=dict(part.split(b'=',1) for part in (p/'environ').read_bytes().split(bytes([0])) if b'=' in part)
  return env.get(b'SLURM_JOB_ID')==record['JobID'].encode() and env.get(b'KMM7_SOLVE_FOLDER')==record['SolveFolder'].encode()
 except (OSError,KeyError):return False

def pressure_action(root,available_gib,threshold,cancel,is_live=live):
 if not callable(available_gib) and available_gib>=threshold:return None
 with(root/'pressure.lock').open('a')as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  last=root/'last-action.json';now=time.time()
  previous=json.loads(last.read_text()) if last.exists() else None
  if previous and now-previous['ServerUnix']<30:return None
  records=[]
  for p in root.glob('job-*.json'):
   try:
    value=json.loads(p.read_text())
    if is_live(value):records.append(value)
   except (OSError,ValueError):pass
  if not records:return None
  if previous and any(v['JobID']==previous['VictimJobID'] for v in records):return None
  available_gib=available_gib() if callable(available_gib) else available_gib
  if available_gib>=threshold:return None
  victim=max(records,key=lambda v:int(v['JobID']))
  action=dict(ServerUnix=now,VictimJobID=victim['JobID'],AvailableGiB=available_gib,ThresholdGiB=threshold,OnlyOneVictim=True)
  save(last,action)
  output=Path(victim['Output']);save(output.with_name('guard-action-'+output.name),action)
  cancel(victim['JobID']);return action

def run(parent,job,output,folder,threshold):
 base=Path('/tmp')/('bfss-klower-'+str(os.getuid()));root=base/'guard-registry-v2';root.mkdir(mode=0o700,parents=True,exist_ok=True)
 assert root.stat().st_uid==os.getuid() and not root.is_symlink() and root.resolve().parent==base.resolve()
 record=dict(ParentPID=parent,JobID=job,Output=str(output),SolveFolder=str(folder));save(root/('job-'+job+'.json'),record)
 while(Path('/proc')/str(parent)).exists():
  memory={k:int(v.split()[0])*1024 for k,v in(s.split(':',1)for s in Path('/proc/meminfo').read_text().splitlines())};available=memory['MemAvailable']/1024**3
  save(output,dict(JobID=job,Node=os.uname()[1],AvailableGiB=available,LowSamples=int(available<threshold),ThresholdGiB=threshold,CoordinatedGuard=True))
  def current_available():
   values={k:int(v.split()[0])*1024 for k,v in(s.split(':',1)for s in Path('/proc/meminfo').read_text().splitlines())};return values['MemAvailable']/1024**3
  pressure_action(root,current_available,threshold,lambda victim:subprocess.run(['/rmprog/slurm/v22.05.7/bin/scancel','--full','--signal=KILL',victim],timeout=15))
  time.sleep(.5)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--parent',type=int,required=True);p.add_argument('--job',required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--folder',type=Path,required=True);p.add_argument('--threshold',type=float,default=32);a=p.parse_args();run(a.parent,a.job,a.output,a.folder,a.threshold)
