"""Dispatch nine lower-K cases fairly, then their corresponding upper-K cases."""
import copy,fcntl,json,os,subprocess,time,traceback
from fractions import Fraction
from pathlib import Path
from K_interval_runtime_v1 import H,ROOT,PY,B,read,save,sha,alive,resources,choose,command
HERE=Path(__file__).resolve().parent;PREFIX='su3-high-Ward-Kinterval-'

def phase_ready(case):
 for name in ['terminal-result.json','phase-transition.json']:
  p=case/name
  if p.is_file() and read(p).get('ReadyForNextPhase'):return True
 return False
def events(case):
 p=case/'native.stdout';items=[]
 if p.is_file():
  with p.open() as stream:
   for line in stream:
    if not line.startswith('{'):continue
    try:d=json.loads(line)
    except ValueError:continue
    if d.get('Type','').startswith('K-'):items.append(d)
 return items
def submit(point,sense,allocation,excluded):
 key=point+'-'+sense;case=ROOT/'cases'/key;case.mkdir(parents=True,exist_ok=True);base=H/'K-interval-expansion-v1'/sense/'native-ready.json';top=read(base);m=copy.deepcopy(top['Points'][point]);m.update(allocation,Sense=sense,NativeStartupGateDirectory=str(case/'gates'),SourcePreparedManifest=str(base),SourcePreparedManifestSHA256=sha(base));manifest=case/'native-ready.json';save(manifest,dict(Passed=True,All348PhysicalConesAccountedFor=True,Points={point:m},Variables=488,PrecisionBits=512,OriginalCoordinateAuditRequired=True,PhysicalBoundCertified=False));manifest.chmod(0o600);label=PREFIX+point.replace('.','p')+'-'+sense+'-v1'
 args=[B+'srun','--mpi=pmix_v3','--partition='+m['Partition'],'--nodes='+str(m['NodeCount']),'--ntasks='+str(m['Ranks']),'--ntasks-per-node='+str(m['RanksPerNode']),'--cpus-per-task=1','--nodelist='+','.join(m['Nodes']),'--exclude='+','.join(sorted(excluded)),'--cpu-bind=cores','--kill-on-bad-exit=1','--wait=0','--mem=1M','--time=0','--chdir=/tmp','--job-name='+label,PY,'-B','-u',str(HERE/'K_interval_native_worker_v1.py')]
 env=dict(os.environ,WARD_SDP_POINT=point,WARD_K_NATIVE_MANIFEST=str(manifest),SINGULARITYENV_OMPI_MCA_btl='self,tcp',SINGULARITYENV_OMPI_MCA_pml='ob1',SLURM_PMIX_FENCE='tree',SLURM_PMIX_DIRECT_CONN='0',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PMIX_MCA_psec='native',PMIX_MCA_gds='hash',PYTHONDONTWRITEBYTECODE='1')
 with (case/'native.stdout').open('wb') as out,(case/'native.stderr').open('wb') as err:proc=subprocess.Popen(args,stdout=out,stderr=err,start_new_session=True,env=env)
 rec=dict(PID=proc.pid,Key=key,Point=point,Sense=sense,Name=label,NativeManifest=str(manifest),NativeManifestSHA256=sha(manifest),Source=str(HERE),Variables=488,Cones=348,PrecisionBits=512,ExcludedGnall=True,**allocation);save(case/'submission.json',rec);return rec
def handle(case,rec,jobs):
 items=events(case);current=next((j for j in jobs if j['Name']==rec['Name']),None);ready={d['Node']:d for d in items if d['Type']=='K-node-input-ready'};returned={d['Node']:d for d in items if d['Type']=='K-native-returned'};job=next(iter(ready.values()))['JobID'] if ready else current['JobID'] if current else rec.get('JobID');progress=[d for d in items if d['Type']=='K-native-progress']
 if job and rec.get('JobID')!=job:rec['JobID']=job;save(case/'submission.json',rec)
 if progress:
  latest=progress[-1]['Iteration'];save(case/'latest-iteration.json',dict(JobID=job,Point=rec['Point'],Sense=rec['Sense'],Iteration=latest))
  if 0<=Fraction(latest['gap'])<=Fraction('1e-7'):save(case/'gap-qualified.json',dict(NativeGap=latest['gap'],Iteration=latest['iteration'],OriginalCoordinateCertificateNotClaimed=True))
 if job and len(ready)==rec['NodeCount'] and not (case/'gates'/(job+'.json')).is_file():
  assert set(ready)==set(range(rec['NodeCount'])) and len({d['InputSHA256'] for d in ready.values()})==1 and all(d['NativeManifestSHA256']==rec['NativeManifestSHA256'] for d in ready.values());save(case/'gates'/(job+'.json'),dict(Passed=True,AllNodeInputsReady=True,NativeManifestSHA256=rec['NativeManifestSHA256'],InputSHA256=next(iter(ready.values()))['InputSHA256']))
 if job and len(returned)==rec['NodeCount'] and not (case/'terminal-result.json').is_file():
  marker=case/'collector-launch.json'
  if not marker.is_file():
   save(case/'returned-nodes.json',dict(Nodes=list(returned.values())))
   with (case/'collector.stdout').open('wb') as out,(case/'collector.stderr').open('wb') as err:proc=subprocess.Popen([PY,'-B','-u',str(HERE/'K_interval_terminal_collect_v1.py'),rec['Key']],stdout=out,stderr=err,start_new_session=True,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'))
   save(marker,dict(PID=proc.pid,Source=str(HERE)))
 if (case/'gap-qualified.json').is_file() and not phase_ready(case) and not returned and not (case/'gap-capture-superseded-by-native-return.json').is_file() and len(ready)==rec['NodeCount'] and (current or (case/'phase-transition-intent.json').is_file()):
  marker=case/'gap-capture-launch.json';previous=read(marker) if marker.is_file() else {}
  if not alive(previous.get('PID',-1)) and time.time()-previous.get('StartedAtUnix',0)>=60:
   with (case/'gap-capture.stdout').open('ab') as out,(case/'gap-capture.stderr').open('ab') as err:proc=subprocess.Popen([PY,'-B','-u',str(HERE/'K_interval_gap_capture_controller_v1.py'),rec['Key']],stdout=out,stderr=err,start_new_session=True,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'))
   save(marker,dict(PID=proc.pid,Source=str(HERE),StartedAtUnix=time.time(),FullBinaryCaptureRequiredBeforeCancel=True))
 if not current and not alive(rec['PID']) and not (case/'terminal-result.json').is_file() and not (case/'phase-transition-intent.json').is_file() and not (case/'phase-transition.json').is_file() and len(returned)!=rec['NodeCount']:
  save(case/'failure.json',dict(FailedBeforeTerminalArchive=True,ReadyNodes=len(ready),ReturnedNodes=len(returned),JobID=job,CheckpointsMayRemainInNodeScratch=True,NoAutomaticColdRetry=True,OtherNativeJobsUnchanged=True))
 status=dict(JobID=job,QueueState=current['State'] if current else None,ReadyNodes=len(ready),ExpectedNodes=rec['NodeCount'],ReturnedNodes=len(returned),NativeStarted=any(d['Type']=='K-native-starting' for d in items),ArchiveComplete=(case/'terminal-result.json').is_file(),Failed=(case/'failure.json').is_file(),Ranks=rec['Ranks'],NodeCount=rec['NodeCount'])
 status.update(GapOnlyTransitionComplete=(case/'phase-transition.json').is_file(),GapCaptureInProgress=(case/'gap-capture-launch.json').is_file() and alive(read(case/'gap-capture-launch.json')['PID']),ReadyForNextPhase=phase_ready(case))
 if progress:status['LastIteration']={k:progress[-1]['Iteration'][k] for k in ['iteration','iter_time','gap','P-err','D-err']}
 return status
def main():
 ROOT.mkdir(parents=True,exist_ok=True);lock=(ROOT/'controller.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);request=read(H/'K-interval-expansion-v1/request.json');points=request['Points'];assert len(points)==9;prepared=read(H/'K-interval-expansion-v1/input-preparation-result.json');assert prepared['Passed'] and prepared['PreparedCases']==18
 while True:
  try:quota,running,pool,excluded,jobs=resources()
  except (subprocess.TimeoutExpired,subprocess.CalledProcessError) as error:
   save(ROOT/'queue-warning.json',dict(ErrorType=type(error).__name__,Error=str(error),Retrying=True,NoJobExitInferred=True,AllHealthyNativeJobsPreserved=True));time.sleep(10);continue
  submissions={p.parent.name:read(p) for p in (ROOT/'cases').glob('*/submission.json')} if (ROOT/'cases').is_dir() else {};states={key:handle(ROOT/'cases'/key,rec,jobs) for key,rec in submissions.items()};pending=sum(j['CPUs'] for j in jobs if j['State']=='PENDING' and j['Name'].startswith(PREFIX));unregistered=sum(r['Ranks'] for r in submissions.values() if alive(r['PID']) and not any(j['Name']==r['Name'] for j in jobs));budget=max(0,quota-running-pending-unregistered);reserved=set()
  for key,rec in submissions.items():
   if alive(rec['PID']) or any(j['Name']==rec['Name'] for j in jobs):reserved.update(rec['Nodes'])
  reservation_error=False
  for j in jobs:
   if j['State'] in ['RUNNING','PENDING','CONFIGURING','COMPLETING'] and any(s in j['Name'] for s in ['r2r4-','fixed-upper-','global-x2-']) and j['Nodes'] and '(' not in j['Nodes']:
    try:reserved.update(command([B+'scontrol','show','hostnames',j['Nodes']]).splitlines())
    except (subprocess.TimeoutExpired,subprocess.CalledProcessError) as error:
     save(ROOT/'queue-warning.json',dict(ErrorType=type(error).__name__,Error=str(error),Retrying=True,NoNewSubmissionOnIncompleteReservationInfo=True));reservation_error=True;break
  if reservation_error:time.sleep(10);continue
  candidates=[]
  for point in points:
   lower=ROOT/'cases'/(point+'-lower')
   for sense in ['lower','upper']:
    key=point+'-'+sense
    if key in submissions:continue
    if sense=='upper' and not phase_ready(lower):continue
    candidates.append((point,sense))
  for i,(point,sense) in enumerate(candidates):
   share=budget//(len(candidates)-i)
   if not share:break
   template=read(H/'K-interval-expansion-v1'/sense/'native-ready.json')['Points'][point];allocation=choose(template['Orders'],pool,share,reserved)
   if not allocation:continue
   rec=submit(point,sense,allocation,excluded);submissions[rec['Key']]=rec;reserved.update(rec['Nodes']);budget-=rec['Ranks']
  completed={key:phase_ready(ROOT/'cases'/key) for key in submissions if any((ROOT/'cases'/key/name).is_file() for name in ['terminal-result.json','phase-transition.json'])};save(ROOT/'status.json',dict(Stage='new-nine-K-points-native-lower-then-upper',ExpectedCases=18,SubmittedCases=len(submissions),NativeCases=states,CompletedNativeArchives=[key for key in completed if (ROOT/'cases'/key/'terminal-result.json').is_file()],CompletedCapturedGapPhases=[key for key in completed if (ROOT/'cases'/key/'phase-transition.json').is_file()],GapQualifiedCompletedCases=[k for k,v in completed.items() if v],AccountQuota=quota,RunningAccountCPUs=running,AvailableBudgetAfterDispatch=budget,ExcludedGnall=True,PrecisionBits=512,Variables=488,GapOnlyHandoffEnabled=True,FullBinaryAndCapturedGapReplayRequired=True,OtherNativeJobsUnchanged=True,PhysicalBoundsCertified=False))
  if len(completed)==18:
   save(ROOT/'result.json',dict(Passed=all(completed.values()),CompletedCases=18,OriginalCoordinateAuditRequired=True,PhysicalBoundsCertified=False));return
  time.sleep(10)
if __name__=='__main__':
 try:main()
 except Exception:save(ROOT/'controller-error.json',dict(Error=traceback.format_exc(),OtherNativeJobsUnchanged=True));raise
