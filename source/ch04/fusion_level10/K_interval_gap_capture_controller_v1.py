"""Capture every shard before a gap-only transition; never forge a native terminal."""
import base64,fcntl,hashlib,json,os,re,subprocess,sys,time,traceback,zipfile
from pathlib import Path
from K_interval_runtime_v1 import ROOT,H,PY,B,read,save,sha,alive,command

HERE=Path(__file__).resolve().parent
def frames(path,kind=None):
 if not path.is_file():return []
 records=[]
 with path.open() as stream:
  for line in stream:
   if not line.startswith('{'):continue
   try:item=json.loads(line)
   except ValueError:continue
   if kind is None or item.get('Type')==kind:records.append(item)
 return records

def collect_node(folder,label,task):
 log=folder/(label+'.stdout');items=frames(log);last=next((r for r in reversed(items) if r.get('Type')=='complete'),None)
 if last is None:return None
 assert last['Passed'] and last['Point']==task['Point'] and last['Generation']==task['Generation'] and last['NodeIndex']==task['NodeIndex'];archive=folder/(label+'.zip');offset=0
 with archive.open('wb') as stream:
  for item in items:
   if item.get('Type')!='archive-chunk':continue
   chunk=base64.b64decode(item['Data'],validate=True);assert item['Offset']==offset and hashlib.sha256(chunk).hexdigest()==item['SHA256'];stream.write(chunk);offset+=len(chunk)
 assert archive.stat().st_size==last['ArchiveBytes'] and sha(archive)==last['ArchiveSHA256'];dest=folder/label;dest.mkdir(exist_ok=True)
 with zipfile.ZipFile(archive) as stream:
  proof=json.loads(stream.read('result.json'));assert proof['InputManifestSHA256']==task['InputManifestSHA256'] and all(proof[k]==task[k] for k in ['JobID','Point','Generation','NodeIndex','Variables','RanksPerNode']);expected={'checkpoint_%d_%d'%(task['Generation'],r) for r in range(task['NodeIndex']*task['RanksPerNode'],(task['NodeIndex']+1)*task['RanksPerNode'])};assert set(proof['Files'])==expected and set(stream.namelist())==expected|{'result.json'}
  for name in sorted(expected):
   assert Path(name).name==name;raw=stream.read(name);rec=proof['Files'][name];assert len(raw)==rec['Bytes'] and hashlib.sha256(raw).hexdigest()==rec['SHA256'];(dest/name).write_bytes(raw)
  (dest/'result.json').write_text(json.dumps(proof,separators=(',',':')))
 return dict(Directory=str(dest),Archive=str(archive),ArchiveSHA256=last['ArchiveSHA256'],ArchiveBytes=last['ArchiveBytes'],Proof=proof)

def finalize(case,rec,intent):
 assert intent['AllFullBinaryShardsSHA256Verified'] and intent['CapturedGenerationGapQualified'] and intent['NativeManifestSHA256']==rec['NativeManifestSHA256']
 assert sha(intent['CaptureManifest'])==intent['CaptureManifestSHA256'] and intent['GapReplay']['CaptureManifestSHA256']==intent['CaptureManifestSHA256'] and intent['GapReplay']['GapQualified'] and intent['GapReplay']['NativeManifestSHA256']==rec['NativeManifestSHA256']
 for source in intent['Sources'].values():assert sha(source['Archive'])==source['ArchiveSHA256']
 native=frames(case/'native.stdout')
 if any(r.get('Type')=='K-native-returned' for r in native) or (case/'collector-launch.json').is_file():
  save(case/'gap-capture-superseded-by-native-return.json',dict(NativeArchiveTakesPrecedence=True,NoCancellationPerformed=True));return
 job=rec['JobID'];rows=command([B+'squeue','-h','-j',job,'-o','%i|%200j|%T']).splitlines()
 if rows:
  assert len(rows)==1;identity,name,state=[x.strip() for x in rows[0].split('|')];assert identity==job and name==rec['Name'] and name.startswith('su3-high-Ward-Kinterval-')
  forbidden=H/'user-cancelled-stalled-jobs-20261214.json';assert job not in ['17406884','17400371','17402318','17389511']
  save(case/'gap-cancel-request.json',dict(JobID=job,FullBinaryPreserved=True,CapturedGapQualified=True,NativeManifestSHA256=rec['NativeManifestSHA256'],RequestedAtUnix=time.time()))
  command([B+'scancel',job])
  while command([B+'squeue','-h','-j',job,'-o','%i']).strip():time.sleep(2)
 else:assert (case/'gap-cancel-request.json').is_file(),'No prior verified cancellation request; do not infer job outcome'
 result=dict(Passed=True,ReadyForNextPhase=True,JobID=job,Point=rec['Point'],Sense=rec['Sense'],Generation=intent['Generation'],CaptureManifest=intent['CaptureManifest'],CaptureManifestSHA256=intent['CaptureManifestSHA256'],CapturedGapReplay=intent['GapReplay'],AllFullBinaryShardsSHA256Verified=True,All348XYAndGlobalXContainedInSavedBinary=True,NoPrimalOrDualResidualGate=True,CancelledOnlyAfterDurableCapture=True,LiveCheckpointNotNativeOptimal=True,NativeTerminalOutNotFabricated=True,OriginalCoordinateAuditRequiresBinaryDecoding=True,PhysicalBoundCertified=False,NativeManifestSHA256=rec['NativeManifestSHA256']);save(case/'phase-transition.json',result)

def main():
 key=sys.argv[1];case=ROOT/'cases'/key;lock=(case/'gap-capture.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);rec=read(case/'submission.json');assert rec['Key']==key;manifest=Path(rec['NativeManifest']);assert sha(manifest)==rec['NativeManifestSHA256'];m=read(manifest)['Points'][rec['Point']]
 if (case/'phase-transition.json').is_file() or (case/'terminal-result.json').is_file():return
 intentpath=case/'phase-transition-intent.json'
 if intentpath.is_file():finalize(case,rec,read(intentpath));return
 stats=os.statvfs(str(case));assert stats.f_bavail*stats.f_frsize>=2*1024**3,'Durable HOME archive free-space guard'
 items=frames(case/'native.stdout');ready={r['Node']:r for r in items if r.get('Type')=='K-node-input-ready'};assert set(ready)==set(range(rec['NodeCount']));assert not any(r.get('Type')=='K-native-returned' for r in items)
 nodes=[ready[i]['NodeName'] for i in range(rec['NodeCount'])];job=rec['JobID'];code="from pathlib import Path;print((Path('/tmp/su3-K-interval-"+job+"')/'checkpoint/checkpoint.json').read_text())"
 args=[B+'srun','--overlap','--exact','--jobid='+job,'--mpi=none','--nodes=1','--ntasks=1','--cpus-per-task=1','--mem=1M','--cpu-bind=none','--chdir=/tmp','--nodelist='+nodes[0],'/usr/bin/python3','-c',code]
 metadata=json.loads(subprocess.check_output(args,universal_newlines=True,timeout=30));assert metadata['version']=='3.1.0-197-gd1877a06' and int(metadata['options']['precision'])==512;generation=metadata['current'];attempt=case/'gap-capture-last-generation.json'
 if attempt.is_file() and read(attempt)['Generation']==generation:return
 save(attempt,dict(Generation=generation,StartedAtUnix=time.time(),CapturedGenerationNotYetQualified=True));folder=case/'gap-captures'/('g-'+str(generation));folder.mkdir(parents=True,exist_ok=True)
 with (case/'native.stdout').open('rb') as stream:head=stream.read(512*1024).decode(errors='replace')
 assert 'Block Grid Mapping' in head;mapping={}
 for line in head[head.index('Block Grid Mapping'):].splitlines():
  match=re.match(r'^(\d+)\s+(\d+)\s+([\d.e+\-]+)\s+\{(.*)\}\s*$',line)
  if not match:continue
  index=int(match[1]);assert index not in mapping and int(match[2])==m['RanksPerNode'];pairs=[(int(i),int(n)) for i,n in re.findall(r'(\d+)\((\d+)\)',match[4])];assert all(m['Orders'][bi]==n for bi,n in pairs);mapping[index]=[bi for bi,n in pairs]
  if len(mapping)==m['NodeCount']:break
 assert set(mapping)==set(range(m['NodeCount'])) and sorted(b for group in mapping.values() for b in group)==list(range(348));schema=read(HERE/'checkpoint-serializer-source-proof.json');tasks={};processes={}
 for index,node in enumerate(nodes):
  label='node-%03d'%index;task=dict(Point=rec['Point'],Sense=rec['Sense'],JobID=job,Generation=generation,NodeIndex=index,RanksPerNode=m['RanksPerNode'],Variables=488,Orders=m['Orders'],Blocks=mapping[index],InputManifestSHA256=rec['NativeManifestSHA256'],GlobalPlanSHA256=rec['NativeManifestSHA256'],NativeVersion=metadata['version'],SerializerSourceProof=schema);tasks[label]=task;cfg=folder/(label+'.json');save(cfg,task)
  args=[B+'srun','--overlap','--exact','--jobid='+job,'--mpi=none','--nodes=1','--ntasks=1','--cpus-per-task=1','--mem=1M','--cpu-bind=none','--chdir=/tmp','--nodelist='+node,PY,'-B','-u',str(HERE/'K_interval_gap_capture_node_v1.py'),str(cfg)]
  with (folder/(label+'.stdout')).open('wb') as out,(folder/(label+'.stderr')).open('wb') as err:processes[label]=subprocess.Popen(args,stdout=out,stderr=err,start_new_session=True,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'))
 done={}
 while len(done)<len(tasks):
  for label,task in tasks.items():
   if label in done:continue
   # Read archives only after the writer exits, avoiding repeated payload scans.
   if processes[label].poll() is None:continue
   result=collect_node(folder,label,task)
   if result is None:raise RuntimeError('Live capture failed on '+label+'; native remains running; inspect '+str(folder/(label+'.stderr')))
   done[label]=result
  if len(done)<len(tasks):time.sleep(2)
 geometries=None;hashes=set()
 for source in done.values():
  proof=source['Proof'];hashes.add(proof['CanonicalXHash']);candidates={tuple(v) for v in proof['GridCandidates']};geometries=candidates if geometries is None else geometries&candidates
 assert len(hashes)==1 and len(geometries)==1
 sources={str(r['Proof']['NodeIndex']):{k:v for k,v in r.items() if k!='Proof'} for r in done.values()};cfg=dict(Point=rec['Point'],Sense=rec['Sense'],JobID=job,Generation=generation,Grid=list(next(iter(geometries))),Sources=sources,Metadata=metadata,NativeManifest=str(manifest),NativeManifestSHA256=rec['NativeManifestSHA256'],AllFullBinaryShardsSHA256Verified=True,All348XYAndGlobalXContainedInSavedBinary=True,LiveCheckpointNotNativeOptimal=True);snapshot=folder/'capture-manifest.json';save(snapshot,cfg)
 args=[B+'srun','--overlap','--exact','--jobid=17398376','--mpi=none','--nodes=1','--ntasks=1','--cpus-per-task=1','--mem=1M','--cpu-bind=none','--chdir=/tmp','--nodelist=ibc11b11n13',PY,'-B','-u',str(HERE/'K_interval_gap_replay_worker_v1.py'),str(snapshot)]
 with (folder/'replay.stdout').open('wb') as out,(folder/'replay.stderr').open('wb') as err:proc=subprocess.Popen(args,stdout=out,stderr=err,start_new_session=True,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
 while proc.poll() is None:time.sleep(2)
 replay=next((r['Result'] for r in frames(folder/'replay.stdout') if r.get('Type')=='K-live-gap-replay-complete'),None);assert proc.returncode==0 and replay and replay['Passed'];save(folder/'gap-replay.json',replay)
 if not replay['GapQualified']:save(case/'gap-capture-awaiting-newer-generation.json',dict(Generation=generation,CapturedGapUpperBound=replay['CapturedGapUpperBound'],NativeStillRunning=True));return
 intent=dict(AllFullBinaryShardsSHA256Verified=True,CapturedGenerationGapQualified=True,Generation=generation,NativeManifestSHA256=rec['NativeManifestSHA256'],CaptureManifest=str(snapshot),CaptureManifestSHA256=sha(snapshot),Sources=sources,GapReplay=replay);save(intentpath,intent);finalize(case,rec,intent)

if __name__=='__main__':
 try:main()
 except Exception:save(ROOT/'cases'/sys.argv[1]/'gap-capture-error.json',dict(Error=traceback.format_exc(),NoUnverifiedGapTransitionPerformed=True,ScientificCheckpointsPreserved=True));raise
