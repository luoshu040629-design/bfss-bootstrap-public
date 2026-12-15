"""Build and run direct global x2 minimum/maximum on the full admitted model."""
import copy,fcntl,json,os,secrets,subprocess,sys,time,traceback,urllib.parse
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from full_raw_export_controller_v1 import resources,read,save,sha,B,PY,H,R
ROOT=H/'global-x2-family-v1';P=H/'global-x2-pilots-v1';E=H/'full-raw-rechart-export-v1'
POINTS=[dict(Label='min-x2',Sign=1),dict(Label='max-x2',Sign=-1)]

def alive(pid):
 p=Path('/proc')/str(pid)/'status';return p.is_file() and '\nState:\tZ' not in p.read_text()

def monitor_solver_jobs():
 # An unsuccessful queue query is unknown state, never evidence of job exit.
 text=subprocess.check_output([B+'squeue','-h','-u','yangzhenb','-o','%i|%200j|%T|%C|%N'],universal_newlines=True,timeout=20)
 jobs=[]
 for line in text.splitlines():
  if not line.strip():continue
  fields=line.split('|')
  if len(fields)!=5:raise ValueError('Malformed Slurm queue record')
  job,name,state,cpus,nodes=[field.strip() for field in fields]
  if not job or not name or not state:raise ValueError('Incomplete Slurm queue record')
  jobs.append(dict(JobID=job,Name=name,State=state,CPUs=int(cpus),Nodes=nodes))
 return [j for j in jobs if j['Name'].startswith('su3-high-Ward-global-x2-') and '-export-' not in j['Name'] and '-service-' not in j['Name']]
def server_ready(label):
 path=ROOT/(label+'-service.stdout')
 if not path.is_file():return None
 for line in path.read_text().splitlines():
  try:item=json.loads(line)
  except ValueError:continue
  if item.get('Type')=='artifact-server-ready':return item
 return None

def export(configs):
 active={p.stem:read(p) for p in (ROOT/'submissions').glob('*.json')} if (ROOT/'submissions').is_dir() else {}
 done={p.stem:read(p) for p in (ROOT/'completed').glob('*.json')} if (ROOT/'completed').is_dir() else {};services={}
 while len(done)<len(configs) or len(services)<len(configs):
  quota,running,pool,excluded,jobs=resources();budget=max(0,quota-running);reserved={r['Node'] for label,r in active.items() if label not in done}
  pending=sum(j['CPUs'] for j in jobs if j['State']=='PENDING' and j['Name'].strip().startswith('su3-high-Ward-global-x2-export-'));budget=max(0,budget-pending)
  for label,cfg in configs.items():
   if label in active or label in done or not budget:continue
   choices=[n for n in pool.values() if n['Node'] not in reserved and n['FreeMemoryMiB']>=128*1024]
   if not choices:continue
   node=max(choices,key=lambda n:(n['Node']==cfg['Task']['Node'],min(n['CPUs'],cfg['Parts']),n['FreeMemoryMiB']))
   cpus=min(node['CPUs'],cfg['Parts'],budget);output=Path('/tmp')/('su3-high-Ward-project-radius-'+HERE.name+'-'+label)
   env=dict(os.environ,WARD_GLOBAL_X2_TASK=cfg['Config'],WARD_OUTPUT_ROOT=str(output),PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
   args=[B+'srun','--partition='+node['Partition'],'--nodes=1','--ntasks=1','--cpus-per-task='+str(cpus),'--nodelist='+node['Node'],
    '--exclude='+','.join(sorted(excluded)),'--mem=1M','--time=0','--chdir=/tmp','--job-name=su3-high-Ward-global-x2-export-'+label,PY,'-B','-u',str(HERE/'full_raw_global_x2_fragments_worker_v1.py')]
   with (ROOT/(label+'.stdout')).open('wb') as stdout,(ROOT/(label+'.stderr')).open('wb') as stderr:proc=subprocess.Popen(args,stdout=stdout,stderr=stderr,start_new_session=True,env=env)
   rec=dict(PID=proc.pid,Node=node['Node'],Partition=node['Partition'],CPUs=cpus,OutputRoot=str(output));active[label]=rec;save(ROOT/'submissions'/(label+'.json'),rec);reserved.add(node['Node']);budget-=cpus
  for label,rec in active.items():
   if label not in done:
    p=ROOT/(label+'.stdout')
    try:result=read(p) if p.is_file() else None
    except ValueError:result=None
    if result is not None:
     assert result['Passed'],result.get('Error');done[label]=result;save(ROOT/'completed'/(label+'.json'),result)
    elif not alive(rec['PID']) and not any(j['Name'].strip()=='su3-high-Ward-global-x2-export-'+label for j in jobs):
     raise RuntimeError('Radius export exited without result: '+label+' '+(ROOT/(label+'.stderr')).read_text()[-2000:])
   if label not in done:continue
   marker=ROOT/'services'/(label+'.json')
   if not marker.is_file():
    files=[]
    for f in done[label]['Files']:
     files.extend([f['SharedVariables']['Path'],f['ExactVariables']['Path']])
     for pt in f['Points'].values():files.extend([pt['NativeConstant']['Path'],pt['ExactConstant']['Path']])
    cfg=ROOT/'service-configs'/(label+'.json');token=secrets.token_hex(32);save(cfg,dict(Root=rec['OutputRoot'],Files=files,Token=token));cfg.chmod(0o600)
    args=[B+'srun','--partition='+rec['Partition'],'--nodes=1','--ntasks=1','--cpus-per-task=1','--nodelist='+rec['Node'],'--mem=1M','--time=0',
     '--chdir=/tmp','--job-name=su3-high-Ward-global-x2-service-'+label,PY,'-B','-u',str(HERE/'full_raw_radius_artifact_server_v1.py'),str(cfg)]
    with (ROOT/(label+'-service.stdout')).open('wb') as stdout,(ROOT/(label+'-service.stderr')).open('wb') as stderr:proc=subprocess.Popen(args,stdout=stdout,stderr=stderr,start_new_session=True)
    save(marker,dict(PID=proc.pid,Token=token,Node=rec['Node'],Root=rec['OutputRoot']));marker.chmod(0o600)
   ready=server_ready(label)
   if ready:services[label]=dict(read(marker),Service=ready)
  save(ROOT/'status.json',dict(Stage='promoting-free-radius-coefficients-for-global-x2',CompletedShards=len(done),ExpectedShards=len(configs),
   CompletedPhysicalBlocks=sum(len(d['Blocks']) for d in done.values()),TotalPhysicalBlocks=348,ReadyFamilyServices=len(services),
   Points=[p['Label'] for p in POINTS],ExistingNineSolversPreserved=True,NewSDPStarted=False))
  if len(done)<len(configs) or len(services)<len(configs):time.sleep(5)
 return done,services


def choose(plan,pool,budget,reserved):
 orders=plan['NativeOrders'];big=max(n**3 for n in orders);desired=(sum(n**3 for n in orders)+big-1)//big;choices=[]
 for partition in {p['Partition'] for p in pool.values()}:
  candidates=[n for n in pool.values() if n['Partition']==partition and n['Node'] not in reserved and n['FreeMemoryMiB']>=128*1024]
  for ranks in sorted({min(n['CPUs'],budget) for n in candidates},reverse=True):
   count=min(desired,len([n for n in candidates if n['CPUs']>=ranks]),budget//ranks)
   if not count:continue
   # Use the quota fairly across the requested points, with the largest useful block grouping.
   pernode=min(ranks,budget//count);nodes=sorted([n for n in candidates if n['CPUs']>=pernode],key=lambda n:(-n['FreeMemoryMiB'],n['Node']))[:count]
   choices.append(dict(Partition=partition,Nodes=[n['Node'] for n in nodes],NodeCount=count,RanksPerNode=pernode,Ranks=count*pernode,
    DesiredNodeGroups=desired,NodeGroupsDerivedFrom='ceil(sum(order^3)/max(order^3))',FullInputOnEveryNode=True,RuntimeDeterminesBlockOwnership=True))
  # Include an allocation below the available CPU count, rather than reducing the node groups.
  count=min(desired,len(candidates));pernode=min(budget//count,max([n['CPUs'] for n in candidates] or [0])) if count else 0
  nodes=sorted([n for n in candidates if n['CPUs']>=pernode],key=lambda n:(-n['FreeMemoryMiB'],n['Node']))[:count] if pernode else []
  if len(nodes)==count and count:
   choices.append(dict(Partition=partition,Nodes=[n['Node'] for n in nodes],NodeCount=count,RanksPerNode=pernode,Ranks=count*pernode,
    DesiredNodeGroups=desired,NodeGroupsDerivedFrom='ceil(sum(order^3)/max(order^3))',FullInputOnEveryNode=True,RuntimeDeterminesBlockOwnership=True))
 return max(choices,key=lambda x:(x['NodeCount'],x['Ranks'])) if choices else None

def headers(objective,orders):
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
 from flint import fmpq,arb,ctx
 ctx.prec=1536;roots={}
 def number(pair):
  a,b=map(fmpq,pair)
  if not a and not b:return '0'
  old=ctx.prec
  try:
   while True:
    roots.setdefault(ctx.prec,arb(2).sqrt());v=arb(a)+arb(b)*roots[ctx.prec];text=v.str(260,radius=False)
    if not v.contains(0) and (v-arb(text)).abs_upper()<v.abs_lower()*arb('1e-250'):return text
    ctx.prec*=2;assert ctx.prec<=32768
  finally:ctx.prec=old
 terms=dict(objective['Coefficients']);offset=number(terms.pop(0,['0','0']));assert set(terms)<=set(range(1,490))
 text='* sdpb.objectiveConst '+offset+'\n489\n'+str(len(orders))+'\n'+' '.join(map(str,orders))+'\n'+' '.join(number(terms.get(k,['0','0'])) for k in range(1,490))+'\n'
 return text,offset

def transfer(service,record):
 rel=str(Path(record['Path']).relative_to(service['Root']));url='http://'+service['Service']['Host']+':'+str(service['Service']['Port'])+'/'+service['Token']+'/'+urllib.parse.quote(rel)
 return dict(record,URL=url)

def make_configs():
 path=ROOT/'configs.json'
 if path.is_file():return read(path)
 while not (E/'result.json').is_file():save(ROOT/'status.json',dict(Stage='waiting-for-final-all348-rechart-fragments',NewSDPStarted=False));time.sleep(5)
 source=read(E/'result.json');assert source['Passed'] and source['All348PhysicalConesTransformed'] and source['AllCoefficientInverseIdentitiesChecked']
 configs={};blocks={b['BlockIndex']:b for b in source['Blocks']}
 for label,shard in source['Shards'].items():
  parts=[];server=source['Services'][label]
  for f in shard['Files']:
   bi=f['BlockIndex'];parts.append(dict(BlockIndex=bi,Part=f['Part'],A=transfer(server,f['Points']['0.375']['ExactConstant']),B=transfer(server,f['Points']['1.5']['ExactConstant']),
    RowPowersTwo=blocks[bi]['Rows'],NativeBlock=blocks[bi]['NativeBlock']))
  cfg=dict(Label=label,Blocks=shard['Blocks'],Parts=parts,CoordinateChartSHA256=source['CoordinateChartSHA256']);path=ROOT/'tasks'/(label+'.json');save(path,cfg)
  configs[label]=dict(Task=dict(Node=server['Node']),Config=str(path),Parts=len(parts))
 save(ROOT/'configs.json',configs);return configs

def build_inputs(done,services):
 if (P/'native-ready.json').is_file():return read(P/'native-ready.json')
 source=read(E/'result.json');oldpath=H/'full-raw-pilots-v1/native-ready.json';old=read(oldpath);sourceplanpath=H/'full-raw-conditioning-v1/global-scaling-plan.json';base=read(sourceplanpath)
 old_export=H/'full-raw-export-v1';old_labels={bi:task['Label'] for task in read(old_export/'plan.json')['Tasks'] for bi in task['Blocks']}
 original={b['BlockIndex']:b for b in source['Blocks']};blocklabel={bi:label for label,s in source['Shards'].items() for bi in s['Blocks']}
 common={(f['BlockIndex'],f['Part']):f for shard in source['Shards'].values() for f in shard['Files']};radial={(f['BlockIndex'],f['Part']):(label,f) for label,shard in done.items() for f in shard['Files']}
 assert set(common)==set(radial) and set(blocklabel)==set(range(348))
 chartproof=read(H/'full-raw-gram-chart-v1/result.json');chart=Path(chartproof['ArchiveDirectory'])/chartproof['ChartArtifact'];assert sha(chart)==source['CoordinateChartSHA256']
 new=dict(Passed=True,Variables=489,ChartSHA256=base['ChartSHA256'],CoordinateChart=str(chart),CoordinateChartSHA256=sha(chart),
  SourceGlobalPlan=str(sourceplanpath),SourceGlobalPlanSHA256=sha(sourceplanpath),SourceNativeManifest=str(oldpath),SourceNativeManifestSHA256=sha(oldpath),
  FixedNormalization=True,FixedR2=False,BaselineX2='3/8',RadiusVariableNativeIndex=489,Points={})
 points={}
 for target in POINTS:
  pt=target['Label'];sign=target['Sign'];pp=dict(Point=pt,VariablePowersTwo=[0]*490,PhysicalToNativeBlock=base['Points']['0.375']['PhysicalToNativeBlock'],
   NativeOrders=base['Points']['0.375']['NativeOrders'],Blocks=[]);cones={};radius_exact={}
  for bi in range(348):
   b=copy.deepcopy(base['Points']['0.375']['Blocks'][bi]);b['RowPowersTwo']=original[bi]['Rows'];b['Point']=pt
   # The two original anchor kernels coincide; affine difference preserves them.
   # Proofs are durably archived in HOME; the original compute /tmp paths
   # in the old scaling plan must not be dereferenced on the login host.
   archived=old_export/(old_labels[bi]+'-complete')/('block-%03d'%bi);ak=archived/'kernel-0p375.json';bk=archived/'kernel-1p5.json'
   other=base['Points']['1.5']['Blocks'][bi];assert sha(ak)==b['KernelProofSHA256'] and sha(bk)==other['KernelProofSHA256']
   oldproof=read(ak);proof2=read(bk);assert oldproof['KernelColumns']==proof2['KernelColumns'] and oldproof['RetainedIndices']==proof2['RetainedIndices']
   proof=dict(oldproof,Point=pt,Method='exact-affine-radius-lift-of-identical-anchor-kernels',AnchorKernelProofSHA256=sha(ak),
    OtherAnchorKernelProofSHA256=sha(bk),NoAdditionalPointSpecificKernelClaimed=True)
   kp=ROOT/'kernels'/pt/('%03d.json'%bi);save(kp,proof);b['KernelProofPath']=str(kp);b['KernelProofSHA256']=sha(kp);pp['Blocks'].append(b)
   native=original[bi]['NativeBlock'];entries=[];derivatives=[]
   for key,f in sorted(common.items()):
    if key[0]!=bi:continue
    rs=source['Services'][blocklabel[bi]];label,rf=radial[key];srv=services[label]
    entries.extend([transfer(rs,f['SharedVariables']),transfer(rs,f['Points']['0.375']['NativeConstant']),transfer(srv,rf['SharedVariables'])])
    record=transfer(srv,rf['ExactVariables']);record['Part']=f['Part'];derivatives.append(record)
   cones[str(native-1)]=dict(PhysicalBlock=bi,Points={pt:entries});radius_exact[str(bi)]=derivatives
  obj=dict(Passed=True,Point=pt,Variables=489,PrecisionBits=512,Coefficients=[[0,[str(sign*3)+'/8','0']],[489,[str(sign),'0']]],
   Objective='minimize x2' if sign==1 else 'minimize negative x2',PhysicalX2Offset='3/8',ExactRadiusCoordinate=True)
  save(ROOT/('objective-'+pt+'.json'),obj);header,offset=headers(obj,pp['NativeOrders']);new['Points'][pt]=pp
  points[pt]=dict(Variables=489,Blocks=348,TotalPhysicalCones=348,PrecisionBits=512,Orders=pp['NativeOrders'],Headers={pt:header},ObjectiveOffsets={pt:offset},
   Cones=cones,OriginalExactPencils=copy.deepcopy(old['Points']['0.375']['OriginalExactPencils']),OriginalRadiusDerivative=radius_exact,
   Runtime=old['Points']['0.375']['Runtime'],SolverSHA256=old['Points']['0.375']['SolverSHA256'],DataRoot=str(R),PhysicalToNativeBlock=pp['PhysicalToNativeBlock'],
   GlobalScalingPlanPath=str(ROOT/'global-scaling-plan.json'),CoordinateChart=str(chart),CoordinateChartSHA256=sha(chart),PhysicalX2Sign=sign,
   SourceNativeManifest=str(oldpath),SourceNativeManifestSHA256=sha(oldpath),SourceGlobalPlan=str(sourceplanpath),SourceGlobalPlanSHA256=sha(sourceplanpath),
   Objective=obj['Objective'],NoFixedK=True,NoArtificialX2Range=True)
 save(ROOT/'global-scaling-plan.json',new);plan_sha=sha(ROOT/'global-scaling-plan.json');reserved=set();planned=0
 while not (H/'user-paused-checkpoints-v1/allocation-release-result.json').is_file():save(P/'status.json',dict(Stage='waiting-for-user-paused-checkpoint-resource-release'));time.sleep(5)
 assert read(H/'user-paused-checkpoints-v1/allocation-release-result.json')['Passed']
 for index,target in enumerate(POINTS):
  pt=target['Label'];allocation=None
  while allocation is None:
   quota,running,pool,excluded,jobs=resources();budget=max(0,(quota-running-planned)//(len(POINTS)-index));allocation=choose(new['Points'][pt],pool,budget,reserved)
   if allocation is None:save(P/'status.json',dict(Stage='waiting-for-memory-safe-global-x2-resources',Point=pt,AccountRunningCPUs=running,AvailableBudget=quota-running));time.sleep(5)
  reserved.update(allocation['Nodes']);planned+=allocation['Ranks'];points[pt].update(allocation);points[pt]['GlobalScalingPlanSHA256']=plan_sha
 manifest=dict(Passed=True,All348PhysicalConesAccountedFor=True,Points=points,Variables=489,FixedR2=False,PhysicalBoundCertified=False,NoNewModelAssumptions=True)
 save(P/'native-ready.json',manifest);(P/'native-ready.json').chmod(0o600);return manifest

def solve(manifest):
 from full_raw_snapshot_collect import collect,digest
 submissions={};objects={}
 for target in POINTS:
  pt=target['Label'];m=manifest['Points'][pt];label='global-x2-'+pt+'-v1';marker=P/'submissions'/(label+'.json')
  if marker.is_file():submissions[pt]=read(marker);continue
  env=dict(os.environ,WARD_SDP_POINT=pt,PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
   SLURM_PMIX_FENCE='tree',SLURM_PMIX_DIRECT_CONN='0',PMIX_MCA_psec='native',PMIX_MCA_gds='hash')
  quota,running,pool,excluded,jobs=resources()
  args=[B+'srun','--partition='+m['Partition'],'--nodes='+str(m['NodeCount']),'--ntasks='+str(m['Ranks']),'--ntasks-per-node='+str(m['RanksPerNode']),
   '--cpus-per-task=1','--nodelist='+','.join(m['Nodes']),'--exclude='+','.join(sorted(excluded)),'--cpu-bind=cores','--kill-on-bad-exit=1','--wait=0',
   '--mem=1M','--time=0','--chdir=/tmp','--mpi=pmix_v3',
   '--job-name=su3-high-Ward-'+label,PY,'-B','-u',str(HERE/'full_raw_global_x2_pilot_worker_v1.py')]
  stdout=P/(label+'.stdout');stderr=P/(label+'.stderr');stdout.parent.mkdir(exist_ok=True)
  with stdout.open('wb') as out,stderr.open('wb') as err:proc=subprocess.Popen(args,stdout=out,stderr=err,start_new_session=True,env=env)
  rec=dict(PID=proc.pid,Point=pt,Label=label,Variables=489,PrecisionBits=512,Ranks=m['Ranks'],Nodes=m['Nodes'],RanksPerNode=m['RanksPerNode'],NativeCones=348)
  save(marker,rec);submissions[pt]=rec;objects[pt]=proc
 complete={};input_sha=digest(P/'native-ready.json')
 while len(complete)<2:
  try:ours=monitor_solver_jobs()
  except (subprocess.SubprocessError,OSError,ValueError) as error:
   save(P/'queue-monitor-warning.json',dict(Stage='retrying-queue-query',Error=str(error),TimeUTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),ExistingSolversUntouched=True,JobExitNotInferred=True))
   time.sleep(5);continue
  ended={}
  for pt,rec in submissions.items():
   ended[pt]=not alive(rec['PID']) and not any(j['Name'].strip()=='su3-high-Ward-'+rec['Label'] for j in ours)
   if ended[pt] and pt not in complete:
    m=manifest['Points'][pt];result=collect(P/(rec['Label']+'.stdout'),P/'terminal-states'/pt,pt,m['NodeCount'],348,489,input_sha)
    if result['ReadyForOriginalCoordinateAudit']:complete[pt]=result
  save(P/'status.json',dict(Stage='direct-global-minimum-and-maximum-x2',Jobs=ours,Submissions=submissions,EndedPoints=ended,TerminalStatesCollected=sorted(complete),
   Variables=489,FixedR2=False,PrecisionBits=512,TotalPhysicalCones=348,PhysicalBoundCertified=False,OriginalCoordinateAuditPending=True,UserPausedPoints=['0.280000','1.5'],QueueMonitorUTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),QueueQueryFailureRetriedWithoutSolverRestart=True))
  if len(complete)<2:time.sleep(5)
 save(P/'terminal-states-result.json',dict(Passed=True,Points=sorted(complete),AllXAndYArchived=True,OriginalCoordinateAuditPending=True,PhysicalBoundCertified=False))

def main():
 ROOT.mkdir(exist_ok=True);P.mkdir(exist_ok=True);lock=(ROOT/'controller.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 if (P/'native-ready.json').is_file():manifest=read(P/'native-ready.json')
 else:
  done,services=export(make_configs());manifest=build_inputs(done,services)
  save(ROOT/'result.json',dict(Passed=True,All348PhysicalConesIncluded=True,Variables=489,FixedR2=False,PrecisionBits=512,NoEquationsRegenerated=True,
   SourceRechartResultSHA256=sha(E/'result.json'),GlobalPlanPath=str(ROOT/'global-scaling-plan.json'),GlobalPlanSHA256=sha(ROOT/'global-scaling-plan.json'),PhysicalBoundCertified=False))
 solve(manifest)
if __name__=='__main__':
 try:main()
 except BaseException:save(ROOT/'controller-error.json',dict(Error=traceback.format_exc(),OtherScientificJobsPreserved=True));raise
