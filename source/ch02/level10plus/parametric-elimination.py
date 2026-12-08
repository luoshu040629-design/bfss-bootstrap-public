"""One common exact elimination, before specializing any x2 value."""
import argparse,fcntl,hashlib,importlib.util,json,os,subprocess,time,traceback
from pathlib import Path
r=Path(__file__).resolve().parent;lift=r/'next/parametric-lift';out=r/'next/parametric-elimination';s='/rmprog/slurm/v22.05.7/bin/';py=str(r.parent/'SU2-public-repro-20261119/env/bin/python3')
def read(p):return json.loads(Path(p).read_text())
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(p,x):
 p=Path(p);t=p.with_suffix('.%d.tmp'%os.getpid());t.write_text(json.dumps(x,indent=None if p.suffix=='.jsonl' else 2));t.replace(p)
def _submit(key,body,dependency=None,array=None,cpus=4):
 p=out/'submission.json';sub=read(p) if p.exists() else {'Jobs':{}}
 if key in sub['Jobs']:return sub['Jobs'][key]
 sh=out/(key+'.sh');sh.write_text('#!/bin/bash\nset -euo pipefail\nulimit -c 0\nulimit -v 25165824\nexport OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1\n'+body+'\n')
 extra=(['--dependency=afterok:'+dependency] if dependency else [])+(['--array='+array] if array else [])
 job=subprocess.check_output([s+'sbatch','--parsable','--partition=cnmix','--nodes=1','--ntasks=1','--cpus-per-task='+str(cpus),'--time=12:00:00','--job-name=L10plus-param-'+key,'--output='+str(r/'logs'/(key+'-%A_%a.out')),'--error='+str(r/'logs'/(key+'-%A_%a.err'))]+extra+[str(sh)],universal_newlines=True,timeout=15).strip().split(';')[0];sub['Jobs'][key]=job;save(p,sub);return job
def submit(key,body,dependency=None,array=None,cpus=4):
 with (out/'submission.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX);return _submit(key,body,dependency,array,cpus)
def command(mode):return py+' '+str(r/'parametric-elimination.py')+' '+mode
def component(i):return out/('component-%04d'%i)
def prepare():
 out.mkdir(exist_ok=True);proof=read(lift/'result.json');assert proof['Passed'] and proof['AllNonlinearProductIdentitiesRetained'] and not proof['X2SpecializedBeforeElimination']
 assert digest(lift/'equations.jsonl')==proof['EquationsSHA256'] and digest(lift/'components-inventory.json')==proof['ComponentInventorySHA256']
 parts=read(lift/'components-inventory.json');coords=read(lift/'coordinate-map.json');assert coords['MaximumCoordinate']<262144
 for name in ['exact-gauge','rational-gauge-input','exact-verify']:
  args=['g++','-std=c++11','-O3',str(out/'bin'/(name+'.cpp'))]
  if name!='exact-gauge':args+=['-lgmpxx','-lgmp']
  subprocess.run(args+['-o',str(out/'bin'/name)],check=True)
 # Mandatory range/phase test at coordinates above both earlier catalogs.
 test=out/'binary-test';test.mkdir(exist_ok=True)
 save(test/'gauge.json',dict(Generators=[2,3],VariableWeightMasks=[[200001,1],[262143,2]]));save(test/'input.jsonl',dict(Indices=[200001,262143],Coefficients=[[[3,'1','1']],[[2,'-1','1']]],Constant=[]))
 subprocess.run([str(out/'bin/rational-gauge-input'),str(test/'input.jsonl'),str(test/'gauge.json'),str(test/'rational.jsonl'),str(test/'rational-result.json')],check=True)
 assert read(test/'rational-result.json')['Passed'] and read(test/'rational.jsonl')['Coefficients']==[[[1,'1','1']],[[1,'-1','1']]]
 save(test/'manifest.json',dict(OriginalFreeCoordinateIndices=[262143]));save(test/'map.jsonl',dict(OriginalCoordinate=200001,Terms=[[262143,'1','1']]))
 args=[str(out/'bin/exact-verify'),str(test/'input.jsonl'),str(test/'gauge.json'),str(test/'manifest.json'),str(test/'map.jsonl'),'0','1',str(test/'verify.json')]
 subprocess.run(args,check=True);assert read(test/'verify.json')['Passed'];save(test/'map.jsonl',dict(OriginalCoordinate=200001,Terms=[[262143,'2','1']]))
 bad=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE);assert bad.returncode and not read(test/'verify.json')['Passed']
 save(out/'binary-test.json',dict(Passed=True,ExtendedCoordinatesVerified=True,WrongMapRejected=True,ConverterSHA256=digest(out/'bin/rational-gauge-input'),VerifierSHA256=digest(out/'bin/exact-verify')))
 spec=importlib.util.spec_from_file_location('a',r/'incremental-algebra.py');a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a);primes=[p for p,roots in a.embeddings([],count=32)]
 plan=dict(Passed=True,Components=parts,Primes=primes,MaximumCoordinate=coords['MaximumCoordinate'],SourceLiftSHA256=digest(lift/'result.json'),X2SpecializedBeforeElimination=False)
 save(out/'plan.json',plan);tasks=[dict(Component=c['Index'],PrimeOrdinal=k) for c in parts for k in range(3)];save(out/'pilot-tasks.json',tasks)
 setup=submit('common-rational-inputs',command('setup'),array='0-'+str(len(parts)-1)+'%16',cpus=8)
 pilot=submit('common-prime-pilots',command('pilot'),dependency=setup,array='0-'+str(len(tasks)-1)+'%24',cpus=8)
 submit('common-pilot-review',command('review'),dependency=pilot,cpus=4)
 print(json.dumps(dict(Prepared=True,Components=len(parts),Columns=[x['ColumnCount'] for x in parts],PilotTasks=len(tasks))))
def setup(index):
 plan=read(out/'plan.json');c=plan['Components'][index];d=component(index);d.mkdir(exist_ok=True);assert digest(c['Path'])==c['SHA256']
 subprocess.run([str(out/'bin/exact-gauge'),c['Path'],str(lift/'field.json'),str(d/'gauge.json')],check=True)
 gauge=read(d/'gauge.json');assert gauge['ExactRationalGauge'] and gauge['IntrinsicFieldRank']==0
 source=d/'rational-source.jsonl';subprocess.run([str(out/'bin/rational-gauge-input'),c['Path'],str(d/'gauge.json'),str(source),str(d/'rational-source-result.json')],check=True)
 assert read(d/'rational-source-result.json')['Passed'];(d/'exact-verify-plus').symlink_to(out/'bin/exact-verify') if not (d/'exact-verify-plus').exists() else None
 proof=read(out/'binary-test.json');save(d/'test.json',proof)
 save(d/'plan.json',dict(Passed=True,Component=c,OriginalInputSHA256=c['SHA256'],GaugePath=str(d/'gauge.json'),GaugeSHA256=digest(d/'gauge.json'),RationalInputPath=str(source),RationalInputSHA256=digest(source),Primes=plan['Primes'],MaximumCoordinate=plan['MaximumCoordinate'],X2SpecializedBeforeElimination=False))
def projection(index,ordinal):
 d=component(index);plan=read(d/'plan.json');p=plan['Primes'][ordinal];target=d/('prime-%d.json'%p)
 if target.exists():
  old=read(target)
  if old.get('Passed') and old.get('InputSHA256')==plan['RationalInputSHA256']:return
 assert digest(plan['RationalInputPath'])==plan['RationalInputSHA256'];c=plan['Component'];source=plan['RationalInputPath'];order=None
 if 'PreferredRowOrder' in plan:
  order=read(plan['PreferredRowOrder']['ProofPath']);source=plan['PreferredRowOrder']['InputPath']
  assert digest(plan['PreferredRowOrder']['ProofPath'])==plan['PreferredRowOrder']['ProofSHA256']
  assert order['Passed'] and order['AllEquationBytesPreservedWithMultiplicities'] and order['Rows']==c['Rows']
  assert order['CanonicalInputSHA256']==plan['RationalInputSHA256'] and digest(source)==order['OrderedInputSHA256']
 subprocess.run([str(r/'next/bin/modular-fast'),source,str(p),str(target),'0',str(c['ColumnCount']),'force-final'],check=True)
 report=read(target);assert report['Passed'] and report['Rows']==c['Rows']
 if report['Rank']<c['ColumnCount']:assert report['ReducedEchelon']
 report.update(InputSHA256=plan['RationalInputSHA256'],BasisCoordinates='rational-gauge')
 if order:report.update(ExecutedInputSHA256=order['OrderedInputSHA256'],ExactRowPermutationProofSHA256=plan['PreferredRowOrder']['ProofSHA256'])
 save(target,report)
def _inspect_component(c,plan):
  d=component(c['Index']);own=read(d/'plan.json');reports=[read(d/('prime-%d.json'%p)) for p in plan['Primes'][:3]]
  assert all(x['Passed'] and x['InputSHA256']==own['RationalInputSHA256'] for x in reports) and len({x['Rank'] for x in reports})==1
  rank=reports[0]['Rank']
  if 'ExpectedRank' not in own:own['ExpectedRank']=rank;save(d/'plan.json',own)
  else:assert own['ExpectedRank']==rank
  if c['Homogeneous'] and rank==c['ColumnCount'] and not (d/'exact-result.json').exists():
   path=d/'zero-map.native.jsonl'
   with path.open('w') as f:
    for j in c['Coordinates']:f.write(json.dumps(dict(OriginalCoordinate=j,Terms=[]),separators=(',',':'))+'\n')
   result=dict(Passed=True,Component=c['Index'],Rows=c['Rows'],Rank=rank,InputSHA256=c['SHA256'],OriginalCoordinateMapPath=str(path),OriginalCoordinateMapSHA256=digest(path),FreeCoordinates=[],ExactOriginalEquationsVerified=True,Method='exact-symbolic-homogeneity-and-three-modular-full-column-rank',X2SpecializedBeforeElimination=False,AllNonlinearProductIdentitiesRetained=True)
   save(d/'exact-result.json',result)
  return dict(Component=c['Index'],Rows=c['Rows'],Columns=c['ColumnCount'],Rank=rank,Free=c['ColumnCount']-rank,Homogeneous=c['Homogeneous'])
def inspect_component(c,plan):
 with (component(c['Index'])/'inspection.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX);return _inspect_component(c,plan)
def review():
 plan=read(out/'plan.json');summary=[];tasks=[]
 for c in plan['Components']:
  summary.append(inspect_component(c,plan))
  if not (component(c['Index'])/'exact-result.json').exists():tasks.extend(dict(Component=c['Index'],PrimeOrdinal=k) for k in range(3,len(plan['Primes'])))
 save(out/'remaining-prime-tasks.json',tasks);save(out/'pilot-summary.json',dict(Passed=True,Components=summary,RemainingPrimeTasks=len(tasks)))
 if tasks and not (out/'streaming-enabled.json').exists():
  job=submit('common-remaining-primes',command('remaining'),array='0-'+str(len(tasks)-1)+'%24',cpus=8)
  submit('common-crt-launch',command('crt-launch'),dependency=job)
 print(json.dumps(dict(Passed=True,Components=summary,RemainingPrimeTasks=len(tasks))))
def launch_component_crt(c,dependency=None):
  d=component(c['Index'])
  if (d/'exact-result.json').exists():return None
  prefix='component-%04d'%c['Index'];base='export BFSS_GAUGE_WORKDIR='+str(d)+'\n'+py+' '+str(r/'parametric-crt.py')
  first=submit(prefix+'-crt-pilot',base+' prepare\n'+base+' pilot',dependency=dependency,cpus=8)
  workers=submit(prefix+'-crt-workers',base+' worker --parts 256',dependency=first,array='0-255%64',cpus=4)
  merge=submit(prefix+'-crt-merge',base+' merge --parts 256',dependency=workers,cpus=8)
  verify=submit(prefix+'-crt-verify',base+' verify --parts 256',dependency=merge,array='0-255%32',cpus=8)
  return submit(prefix+'-crt-publish',base+' publish --parts 256',dependency=verify,cpus=8)
def crt_launch():
 plan=read(out/'plan.json');jobs=[j for j in (launch_component_crt(c) for c in plan['Components']) if j]
 save(out/'crt-stage.json',dict(Passed=True,PublicationJobs=jobs,CommonElimination=True,X2SpecializedBeforeElimination=False))
def streaming():
 plan=read(out/'plan.json')
 with (out/'streaming-controller.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  for unused in range(4000):
   try:
    states=[]
    for c in plan['Components']:
     d=component(c['Index'])
     if not all((d/('prime-%d.json'%p)).exists() for p in plan['Primes'][:3]):states.append(dict(Component=c['Index'],Stage='three-prime-projection'));continue
     try:report=inspect_component(c,plan)
     except (json.JSONDecodeError,KeyError):states.append(dict(Component=c['Index'],Stage='finishing-prime-report'));continue
     if (d/'exact-result.json').exists():report['Stage']='exact-zero-map-complete'
     elif (d/'candidate-exact-result.json').exists():
      assert read(d/'candidate-exact-result.json')['Passed'];report['Stage']='exact-CRT-map-complete'
     else:
      key='component-%04d-remaining-primes'%c['Index'];remaining=submit(key,command('component-projection --component '+str(c['Index'])),array='3-31%24',cpus=8)
      report['PublicationJob']=launch_component_crt(c,dependency=remaining);report['Stage']='parallel-primes-and-CRT'
     states.append(report)
    complete=all(x['Stage'] in ['exact-zero-map-complete','exact-CRT-map-complete'] for x in states)
    save(out/'streaming-status.json',dict(Time=time.time(),Components=states,AllComponentMapsReady=complete,X2SpecializedBeforeElimination=False))
    if complete:return
   except Exception:
    save(out/'streaming-error.json',dict(Time=time.time(),Traceback=traceback.format_exc()));print(traceback.format_exc(),flush=True)
   time.sleep(15)
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['prepare','setup','pilot','review','remaining','crt-launch','streaming','component-projection']);parser.add_argument('--component',type=int);args=parser.parse_args();rank=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
 if args.mode=='setup':setup(rank)
 elif args.mode=='component-projection':assert args.component is not None;projection(args.component,rank)
 elif args.mode in ['pilot','remaining']:
  task=read(out/('pilot-tasks.json' if args.mode=='pilot' else 'remaining-prime-tasks.json'))[rank];projection(task['Component'],task['PrimeOrdinal'])
 else:globals()[args.mode.replace('-','_')]()
