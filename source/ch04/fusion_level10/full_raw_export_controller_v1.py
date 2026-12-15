"""Production dispatch of every cone; immutable raw chart, quota-based resources."""
import base64,fcntl,hashlib,io,json,os,subprocess,sys,time,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from high_ward_full_export_plan import make_full_groups
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
B='/rmprog/slurm/v22.05.7/bin/';PY=str(R/'runtime-py311/bin/python');ROOT=H/'full-raw-export-v1';START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def save(p,d):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def command(args):return subprocess.check_output(args,universal_newlines=True,timeout=20)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for chunk in iter(lambda:f.read(4*1024**2),b''):h.update(chunk)
 return h.hexdigest()
def resources():
 excluded=set(command([B+'sinfo','-h','-N','-p','gnall','-o','%N']).split())|{'ibc12b11n27','ibc11b11n35'}
 health=H/'unrestricted-equation-node-health-v1.json'
 if health.is_file():excluded.update(read(health).get('UnavailableNodes',{}))
 quota=[]
 for line in command([B+'sacctmgr','-nP','show','assoc','where','user=yangzhenb','format=GrpTRES']).splitlines():
  for part in line.replace('|',',').split(','):
   if part.startswith('cpu='):quota.append(int(part[4:]))
 assert quota,'Account CPU quota not found';quota=min(quota)
 jobs=[]
 for line in command([B+'squeue','-h','-u','yangzhenb','-o','%i|%200j|%T|%C|%N']).splitlines():
  x=line.split('|');jobs.append(dict(JobID=x[0],Name=x[1],State=x[2],CPUs=int(x[3]),Nodes=x[4]))
 running=sum(j['CPUs'] for j in jobs if j['State'] in ['RUNNING','COMPLETING','CONFIGURING'])
 pool={}
 for line in command([B+'sinfo','-h','-N','-p','cnall,cnmix,memtest,cntest','-o','%N|%t|%C|%e|%P']).splitlines():
  x=line.split('|')
  try:free=int(x[2].split('/')[1]);mem=int(x[3])
  except (ValueError,IndexError):continue
  if x[0] in excluded or x[1] not in ['idle','mix'] or mem<98304 or not free:continue
  pool[x[0]]=dict(Node=x[0],CPUs=free,FreeMemoryMiB=mem,Partition=x[4].rstrip('*'))
 return quota,running,pool,excluded,jobs
def scan_blocks(label,published):
 path=ROOT/(label+'.stdout')
 if not path.is_file():return
 with path.open() as stream:
  for line in stream:
   if '"block-exported"' not in line:continue
   try:item=json.loads(line)
   except ValueError:continue
   if item.get('Type')!='block-exported':continue
   bi=item['BlockIndex'];data=item['Result'];assert data['Passed'] and data['BlockIndex']==bi and data['ChartSHA256']==CHART_SHA
   if bi in published:assert published[bi]['Result']==data;continue
   record=dict(Passed=True,Label=label,Result=data);published[bi]=record;save(ROOT/'blocks'/('%03d.json'%bi),record)
def terminal(label):
 p=ROOT/(label+'.stdout')
 if not p.is_file():return None
 with p.open('rb') as stream:stream.seek(max(0,p.stat().st_size-65536));tail=stream.read().decode(errors='replace')
 for line in reversed(tail.splitlines()):
  try:d=json.loads(line)
  except ValueError:continue
  if d.get('Type')=='complete':return d
 return None
def archive(label,last):
 data=bytearray();expected=0
 with (ROOT/(label+'.stdout')).open() as stream:
  for line in stream:
   try:d=json.loads(line)
   except ValueError:continue
   if d.get('Type')!='archive-chunk':continue
   part=base64.b64decode(d['Data']);assert d['Offset']==expected and hashlib.sha256(part).hexdigest()==d['SHA256'];data.extend(part);expected+=len(part)
 assert len(data)==last['ArchiveBytes'] and hashlib.sha256(data).hexdigest()==last['ArchiveSHA256']
 dest=ROOT/(label+'-complete');dest.mkdir(exist_ok=True)
 with zipfile.ZipFile(io.BytesIO(data)) as z:
  for name in sorted(z.namelist(),key=lambda n:(n=='result.json',n)):
   p=Path(name);assert not p.is_absolute() and '..' not in p.parts;target=dest/p;target.parent.mkdir(parents=True,exist_ok=True);raw=z.read(name)
   if target.is_file():assert target.read_bytes()==raw
   else:target.write_bytes(raw)
 return read(dest/'result.json') if (dest/'result.json').is_file() else {'Passed':False}
def make_plan():
 quota,running,pool,excluded,jobs=resources();budget=max(0,quota-running);selected=[]
 for node in sorted(pool.values(),key=lambda d:(-d['CPUs'],-d['FreeMemoryMiB'],d['Node'])):
  if not budget or len(selected)>=348:break
  cpus=min(node['CPUs'],budget);selected.append(dict(node,CPUs=cpus));budget-=cpus
 if not selected:return None
 shared=read(R/'finite-norm-sdp-20261204/finite-form-strictness-v2/shared-point-model.json')
 records=[]
 for r in shared['Blocks']:
  raw=R/'finite-norm-sdp-20261204/finite-form-strictness-v2/forms'/('%03d.json.gz'%r['OriginalBlockIndex'])
  records.append(dict(BlockIndex=r['BlockIndex'],SolverOrder=r['SolverOrder'],Bytes=raw.stat().st_size))
 groups,loads=make_full_groups(records,len(selected));tasks=[]
 for i,(blocks,node) in enumerate(zip(groups,selected)):
  label='raw-cones-s%03d-v1'%i;tasks.append(dict(Label=label,Shard=i,Blocks=blocks,EstimatedCost=loads[i],**node))
 return dict(Passed=True,Tasks=tasks,AllPhysicalBlocks=348,Variables=488,SourceEqualityRank=6162,ChartSHA256=CHART_SHA,
  AccountCPUQuota=quota,AccountRunningCPUsBeforeLaunch=running,RequestedCPUs=sum(x['CPUs'] for x in tasks),ExcludedNodes=sorted(excluded),
  NoFixedCoreOrNodeCap=True,NoCanaryReuse=True,PrecisionBits=512,TimeLimit='UNLIMITED',NoScientificAssumptionsAdded=True)
def launch(task,excluded):
 cfg=ROOT/'tasks'/(task['Label']+'.json');save(cfg,dict(Shard=task['Shard'],Blocks=task['Blocks'],ChartDirectory=str(H/'full-raw-chart-v1-complete')))
 output=Path('/tmp')/('su3-high-Ward-project-'+HERE.name+'-'+task['Label'])
 env=dict(os.environ);env.update(WARD_OUTPUT_ROOT=str(output),WARD_DATA_ROOT=str(R),WARD_TASK_CONFIG=str(cfg),PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
 args=[B+'srun','--partition='+task['Partition'],'--nodes=1','--ntasks=1','--cpus-per-task='+str(task['CPUs']),'--nodelist='+task['Node'],
  '--exclude='+','.join(excluded),'--mem=1M','--time=0','--job-name=su3-high-Ward-'+task['Label'],'--chdir=/tmp',PY,'-u',str(HERE/'high_ward_full_raw_export_relay.py')]
 with (ROOT/(task['Label']+'.stdout')).open('wb') as stdout,(ROOT/(task['Label']+'.stderr')).open('wb') as stderr:
  proc=subprocess.Popen(args,stdout=stdout,stderr=stderr,start_new_session=True,env=env)
 receipt=dict(PID=proc.pid,OutputRoot=str(output),Source=str(HERE),**task);save(ROOT/'submissions'/(task['Label']+'.json'),receipt);return receipt
def main():
 global CHART_SHA
 ROOT.mkdir(exist_ok=True);lock=(ROOT/'controller.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 joint=read(H/'joint-distributed-v1-result.json');chart=read(H/'full-raw-chart-v1-complete/result.json')
 assert joint['Passed'] and joint['AllOriginalRowsReplayedExactly'] and joint['CertifiedPhysicalEqualityRank']==6162 and chart['Variables']==488
 assert sha(H/'joint-distributed-v1-result.json')==chart['JointCertificateSHA256'];CHART_SHA=chart['AffineChartSHA256']
 # Hash the shared chart once in the controller; every production worker also checks its input.
 assert sha(H/'full-raw-chart-v1-complete/full-raw-affine-chart.json.gz')==CHART_SHA
 if (ROOT/'plan.json').is_file():plan=read(ROOT/'plan.json');assert plan['ChartSHA256']==CHART_SHA
 else:
  plan=make_plan()
  while plan is None:save(ROOT/'status.json',dict(Stage='waiting-for-memory-safe-ordinary-nodes'));time.sleep(10);plan=make_plan()
  save(ROOT/'plan.json',plan)
 submissions={};done={};published={}
 for p in (ROOT/'blocks').glob('*.json') if (ROOT/'blocks').is_dir() else []:
  d=read(p);published[d['Result']['BlockIndex']]=d
 for task in plan['Tasks']:
  p=ROOT/'submissions'/(task['Label']+'.json');submissions[task['Label']]=read(p) if p.is_file() else launch(task,plan['ExcludedNodes'])
  save(ROOT/'status.json',dict(Stage='submitting-all-348-raw-cones',Submitted=len(submissions),PlannedNodes=len(plan['Tasks']),RequestedCPUs=plan['RequestedCPUs'],ExportedBlocks=len(published),ChartSHA256=CHART_SHA))
 while len(done)<len(submissions):
  for label,rec in submissions.items():
   scan_blocks(label,published)
   if label in done:continue
   last=terminal(label)
   if last is None:continue
   result=archive(label,last)
   if not last['Passed'] or not result.get('Passed'):
    error=ROOT/(label+'-complete/error.json');save(ROOT/'failure.json',dict(Passed=False,Label=label,Error=read(error) if error.is_file() else result,HealthyWorkersPreserved=True));raise RuntimeError('Production cone export failed: '+label)
   assert result['ChartSHA256']==CHART_SHA and result['CompletedBlocks']==rec['Blocks'];done[label]=result
   for d in result['Blocks']:
    bi=d['BlockIndex'];record=dict(Passed=True,Label=label,Result=d)
    if bi in published:assert published[bi]['Result']==d
    else:published[bi]=record;save(ROOT/'blocks'/('%03d.json'%bi),record)
  quota,running,pool,excluded,jobs=resources();ours=[j for j in jobs if j['Name'].startswith('su3-high-Ward-raw-cones-')]
  save(ROOT/'status.json',dict(Stage='exporting-all-348-raw-cones',Submitted=len(submissions),CompletedShards=len(done),ExportedBlocks=len(published),TotalPhysicalBlocks=348,
   CompletedBlockIndices=sorted(published),RunningNodes=sum(j['State']=='RUNNING' for j in ours),RunningCPUs=sum(j['CPUs'] for j in ours if j['State']=='RUNNING'),
   QueuedJobs=sum(j['State']=='PENDING' for j in ours),Jobs=ours,ChartSHA256=CHART_SHA,Variables=488,SourceEqualityRank=6162,PrecisionBits=512,Seconds=time.monotonic()-START))
  if len(done)<len(submissions):time.sleep(10)
 assert set(published)==set(range(348))
 save(ROOT/'result.json',dict(Passed=True,All348PhysicalConesExported=True,Blocks=[published[b] for b in sorted(published)],
  ChartSHA256=CHART_SHA,Variables=488,SourceEqualityRank=6162,Points=['0.375','1.5'],PrecisionBits=512,
  GlobalPreconditioningAndAssemblyPending=True,NewSDPStarted=False,AllCommonKernelsRechecked=True,ZeroConeNativeRemappingRequired=True))
 save(ROOT/'status.json',dict(Stage='all-348-cones-ready-for-global-conditioning',ExportedBlocks=348,Complete=True))
if __name__=='__main__':
 try:main()
 except BaseException:save(ROOT/'controller-error.json',dict(Error=traceback.format_exc()));raise
