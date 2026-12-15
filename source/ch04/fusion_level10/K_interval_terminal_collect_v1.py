"""Preserve every node's binary checkpoint and text solution before phase handoff."""
import concurrent.futures,hashlib,json,os,re,subprocess,sys,tarfile,time,urllib.request
from fractions import Fraction
from pathlib import Path
from K_interval_runtime_v1 import ROOT,PY,B,read,save,sha,alive
HERE=Path(__file__).resolve().parent
def archive_ready(path):
 if not path.is_file():return None
 for line in path.read_text().splitlines():
  try:d=json.loads(line)
  except ValueError:continue
  if d.get('Type')=='K-terminal-archive-ready':return d
 return None
def fetch_and_verify(case,spec,ready):
 index=ready['Node'];record=ready['Archive'];dest=case/'terminal'/('node-%03d.tar.gz'%index);receipt=dest.with_suffix('.verified.json')
 if receipt.is_file():
  result=read(receipt);assert result['ArchiveSHA256']==record['SHA256'] and result['NativeManifestSHA256']==spec['NativeManifestSHA256'] and result['JobID']==spec['JobID'] and result['Node']==index;assert dest.stat().st_size==record['Bytes'] and sha(dest)==record['SHA256'];return result
 dest.parent.mkdir(exist_ok=True);part=dest.with_suffix('.partial');opener=urllib.request.build_opener(urllib.request.ProxyHandler({}));url='http://'+ready['Host']+':'+str(ready['Port'])+'/'+ready['Token']+'/archive'
 if dest.is_file():assert dest.stat().st_size==record['Bytes'] and sha(dest)==record['SHA256']
 else:
  for attempt in range(4):
   try:
    digest=hashlib.sha256();size=0
    with opener.open(url,timeout=120) as response,part.open('wb') as stream:
     for data in iter(lambda:response.read(4*1024**2),b''):stream.write(data);digest.update(data);size+=len(data)
    assert size==record['Bytes'] and digest.hexdigest()==record['SHA256'];part.replace(dest);break
   except Exception:
    if attempt==3:raise
    time.sleep(3)
 files=[];matrices=[];vectors=[];iterations=[];nativeout=None;checkpoints=0
 with tarfile.open(dest,'r:gz') as archive:
  metadata=json.load(archive.extractfile('archive-members.json'));assert metadata['JobID']==spec['JobID'] and metadata['Node']==index and metadata['NativeManifestSHA256']==spec['NativeManifestSHA256'] and metadata['CapturedAfterNativeReturned'];expected={f['Path']:f for f in metadata['Files']};assert len(expected)==len(metadata['Files']);seen=set()
  for member in archive:
   p=Path(member.name);assert member.isfile() and not p.is_absolute() and '..' not in p.parts
   if member.name=='archive-members.json':continue
   assert member.name in expected and member.name not in seen;seen.add(member.name);info=expected[member.name];digest=hashlib.sha256();size=0;capture=member.name in ['out/x.txt','out/out.txt','native-return.json'];content=bytearray()
   with archive.extractfile(member) as stream:
    for data in iter(lambda:stream.read(4*1024**2),b''):
     digest.update(data);size+=len(data)
     if capture:content.extend(data)
   assert size==info['Bytes']==member.size and digest.hexdigest()==info['SHA256'];ref=dict(Archive=str(dest),ArchiveFormat='tar.gz',Member=member.name,SHA256=info['SHA256'],Node=index,JobID=spec['JobID']);files.append(ref)
   match=re.fullmatch(r'out/([XY])_matrix_(\d+)\.txt',member.name)
   if match:
    kind,block=match.group(1),int(match.group(2));assert 0<=block<348;matrices.append(dict(Kind=kind,Block=block,**ref))
   if member.name=='out/x.txt':
    tokens=content.split();assert len(tokens)==490 and tokens[0]==b'488' and tokens[1]==b'1';vectors.append(ref)
   elif member.name=='out/out.txt':nativeout=content.decode()
   elif member.name=='native-return.json':
    returned=json.loads(content);assert returned['JobID']==spec['JobID'] and returned['Node']==index and returned['NativeManifestSHA256']==spec['NativeManifestSHA256'];iterations.append(returned.get('LastIteration'));returncode=returned['ReturnCode']
   if member.name.startswith('checkpoint/'):checkpoints+=1
  assert seen==set(expected)
 result=dict(Passed=True,JobID=spec['JobID'],Node=index,Archive=str(dest),ArchiveSHA256=record['SHA256'],ArchiveBytes=record['Bytes'],AllMembersSHA256Verified=True,NativeManifestSHA256=spec['NativeManifestSHA256'],MatrixSources=matrices,VectorSources=vectors,Files=files,CheckpointFiles=checkpoints,LastIteration=next((x for x in iterations if x),None),ReturnCode=returncode,NativeOut=nativeout,PhysicalBoundCertified=False);save(receipt,result);return result
def main():
 key=sys.argv[1];case=ROOT/'cases'/key;spec=read(case/'submission.json');manifest=Path(spec['NativeManifest']);m=read(manifest)['Points'][spec['Point']];assert sha(manifest)==spec['NativeManifestSHA256'];returned=read(case/'returned-nodes.json');job=spec['JobID'];active={}
 for item in returned['Nodes']:
  index=item['Node'];cfg=case/('archive-node-%03d.json'%index);save(cfg,dict(JobID=job,Node=index,Point=spec['Point'],NativeManifest=str(manifest)));marker=case/('archive-node-%03d-launch.json'%index)
  if marker.is_file():active[index]=read(marker);continue
  args=[B+'srun','--overlap','--exact','--jobid='+job,'--mpi=none','--nodes=1','--ntasks=1','--cpus-per-task=1','--mem=1M','--cpu-bind=none','--chdir=/tmp','--nodelist='+item['NodeName'],PY,'-B','-u',str(HERE/'K_interval_archive_node_v1.py'),str(cfg)]
  with (case/('archive-node-%03d.stdout'%index)).open('wb') as out,(case/('archive-node-%03d.stderr'%index)).open('wb') as err:proc=subprocess.Popen(args,stdout=out,stderr=err,start_new_session=True)
  active[index]=dict(PID=proc.pid,Node=index);save(marker,active[index])
 pending={};done={}
 with concurrent.futures.ThreadPoolExecutor(max_workers=min(4,m['NodeCount'])) as pool:
  while len(done)<m['NodeCount']:
   for index,rec in active.items():
    if index in pending or index in done:continue
    ready=archive_ready(case/('archive-node-%03d.stdout'%index))
    if ready:pending[index]=pool.submit(fetch_and_verify,case,spec,ready)
    elif not alive(rec['PID']):raise RuntimeError('Archive server exited before ready on node '+str(index))
   for index,future in list(pending.items()):
    if future.done():done[index]=future.result();del pending[index]
   save(case/'archive-status.json',dict(Stage='archiving-every-native-node-checkpoint-and-XY',VerifiedNodes=len(done),ExpectedNodes=m['NodeCount'],ActiveTransfers=len(pending)))
   if len(done)<m['NodeCount']:time.sleep(2)
 matrices={};vectors=[]
 for rec in done.values():
  vectors.extend(rec['VectorSources'])
  for item in rec['MatrixSources']:
   k=(item['Kind'],item['Block'])
   if k in matrices:assert matrices[k]['SHA256']==item['SHA256']
   else:matrices[k]=item
 assert set(done)==set(range(m['NodeCount'])) and vectors and {v['SHA256'] for v in vectors}.__len__()==1;assert set(matrices)=={(kind,b) for kind in ['X','Y'] for b in range(348)};assert sum(r['CheckpointFiles'] for r in done.values())>0
 rows=[r['LastIteration'] for r in done.values() if r['LastIteration']];last=max(rows,key=lambda r:int(r['iteration'])) if rows else None;successful=all(r['ReturnCode']==0 for r in done.values());terminalout=next((r['NativeOut'] for r in done.values() if r['NativeOut']),None);metrics={k:v.strip() for k,v in re.findall(r'(?m)^\s*(primalObjective|dualObjective|dualityGap|primalError|dualError)\s*=\s*([^;]+);',terminalout or '')};gap=metrics.get('dualityGap',(last or {}).get('gap'));qualified=bool(gap is not None and 0<=Fraction(gap)<=Fraction('1e-7'))
 result=dict(Passed=True,JobID=job,Point=spec['Point'],Sense=spec['Sense'],Variables=488,NativeCones=348,NodeCount=m['NodeCount'],AllMembersSHA256Verified=True,All348XYMatricesPresent=True,AllProducedBinaryCheckpointsPreserved=True,NodeReceipts=[{k:v for k,v in done[n].items() if k not in ['Files','NativeOut','MatrixSources','VectorSources','LastIteration']} for n in sorted(done)],MatrixSources=list(matrices.values()),VectorSources=vectors,LastIteration=last,NativeOut=terminalout,TerminalMetrics=metrics,NativeReturnCodesSuccessful=successful,GapQualified=qualified,ReadyForNextPhase=qualified and successful,ReadyForOriginalCoordinateAudit=True,PhysicalBoundCertified=False,NativeManifestSHA256=spec['NativeManifestSHA256']);save(case/'terminal-result.json',result)
 save(Path(m['NativeStartupGateDirectory'])/(job+'-terminal-archived.json'),dict(Passed=True,AllMembersSHA256Verified=True,NativeManifestSHA256=spec['NativeManifestSHA256'],AllProducedBinaryCheckpointsPreserved=True,All348XYMatricesPresent=True))
if __name__=='__main__':
 try:main()
 except Exception:
  import traceback
  key=sys.argv[1];save(ROOT/'cases'/key/'archive-error.json',dict(Error=traceback.format_exc(),AllocationNotReleased=True));raise
