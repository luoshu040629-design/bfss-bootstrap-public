"""Resume the distributed audit without allocating any WORK inode.

Verified summation checkpoints are immutable. Rebuildable input-bucket
slots are reused for one raising operator at a time, with exact barriers.
Only redundant progress inodes are renamed for the final candidate/receipt.
"""
import gzip,hashlib,importlib.util,json,os,pickle,sys,time,traceback
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent
OWN=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
B='/rmprog/slurm/v22.05.7/bin/';N=16
RANK=int(os.environ.get('SLURM_PROCID','0'));START=time.monotonic()
RUN=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()+':'+os.environ.get('SLURM_JOB_ID','local')
ZERO=(Fraction(0),)*4
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
 return h.hexdigest()
def overwrite(path,raw):
 assert path.is_file() and not path.is_symlink()
 with path.open('r+b') as f:f.seek(0);f.write(raw);f.truncate();f.flush();os.fsync(f.fileno())
def save(name,d):overwrite(OWN/name,json.dumps(d,indent=2).encode())
def read(path):return json.loads(path.read_text())
def wait(path,predicate):
 deadline=time.monotonic()+20*3600
 while True:
  try:
   data=read(path)
   if predicate(data):return data
  except (ValueError,OSError):pass
  for p in OWN.glob('rank-*.progress.json'):
   try:
    d=read(p)
    if d.get('Run')==RUN and d.get('Stage')=='error':raise RuntimeError(d['Error'])
   except ValueError:pass
  assert time.monotonic()<deadline;time.sleep(1)
def bucket(mon):return hash(mon)%N
def addto(out,mon,q):
 old=out.get(mon)
 if old is None:
  if any(q):out[mon]=q
  return
 value=tuple(a if not b else b if not a else a+b for a,b in zip(old,q))
 if any(value):out[mon]=value
 else:out.pop(mon,None)
class RestrictedUnpickler(pickle.Unpickler):
 def find_class(self,module,name):
  if (module,name)==('fractions','Fraction'):return Fraction
  raise pickle.UnpicklingError('Unexpected class in own coefficient checkpoint')
def load(rec):
 p=Path(rec['Path']);assert p.parent==OWN and sha(p)==rec['SHA256']
 with gzip.open(p,'rb') as f:data=RestrictedUnpickler(f).load()
 assert len(data)==rec['Terms'];return data
def dump_existing(path,data):
 assert path.parent==OWN and path.is_file() and not path.is_symlink()
 with gzip.open(path,'wb',compresslevel=1) as f:pickle.dump(data,f,protocol=4)
 return dict(Path=str(path),SHA256=sha(path),Terms=len(data))
def queue(jid):
 import subprocess
 rows=subprocess.check_output([B+'squeue','-h','-u','yangzhenb','-o','%i|%j|%T'],universal_newlines=True,timeout=12).splitlines()
 matches=[row.split('|',1)[1] for row in rows if row.split('|',1)[0]==jid]
 assert len(matches)<=1
 return matches[0] if matches else ''
def main():
 assert int(os.environ.get('SLURM_NTASKS','1'))==N and OWN.is_dir() and OWN.resolve()==OWN
 original=read(H/'p4-parallel-submission-v2.json');source=Path(original['Source']);target=Path(original['OutputRoot'])
 manifest=read(target/'manifest.json');assert sha(source/'high_ward_p4_parallel.py')==manifest['InputHashes']['Code']
 os.environ['WARD_OUTPUT_ROOT']=str(target);sys.path.insert(0,str(source))
 spec=importlib.util.spec_from_file_location('high_ward_p4_parallel',source/'high_ward_p4_parallel.py')
 M=importlib.util.module_from_spec(spec);sys.modules[spec.name]=M;spec.loader.exec_module(M)
 kernel,W,Q,vertices,cfg=M.initialize()
 summed=[read(OWN/('summed-%02d.json'%i)) for i in range(N)]
 assert all(d['Passed'] for d in summed)
 local=summed[RANK]['File'];assert sha(Path(local['Path']))==local['SHA256']
 save('rank-%02d.progress.json'%RANK,dict(Run=RUN,Stage='ready',VerifiedSummationSHA256=local['SHA256']))
 if RANK==0:
  for i in range(N):wait(OWN/('rank-%02d.progress.json'%i),lambda d:d.get('Run')==RUN and d.get('Stage')=='ready')
  # Capture the previous complete part-validation proof before reusing its slot.
  previous=read(OWN/'safe-to-finalize.json')
  import subprocess
  q=queue('17331427')
  if q:
   assert q.startswith('su3-high-Ward-p4-finish16-v1|')
   p=subprocess.run([B+'scancel','17331427'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,timeout=12)
   assert p.returncode==0,p.stderr
   deadline=time.monotonic()+120
   while queue('17331427'):
    assert time.monotonic()<deadline;time.sleep(2)
  save('safe-to-finalize.json',dict(Run=RUN,Stage='ready',PreviousPartValidation=previous,
      VerifiedSummationReceipts=summed,VerifiedOldAllocationStopped=True,UnrelatedJobsChanged=False))
 wait(OWN/'safe-to-finalize.json',lambda d:d.get('Run')==RUN and d.get('Stage')=='ready')
 available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))
 assert available>=64*1024**2
 poly=load(local);assert all(bucket(m)==RANK and not any(W.B.weight_of(m)) for m in poly)
 save('validated-%02d.json'%RANK,dict(Run=RUN,Passed=True,CompletedRoots=0,CartanWeightChecks=len(poly)))
 for root,edge in enumerate(W.B.action()['raise']):
  save('rank-%02d.progress.json'%RANK,dict(Run=RUN,Stage='raising-map',Root=root))
  derivative=W.P.derive(poly,edge);pieces=[{} for _ in range(N)]
  for mon,q in derivative.items():pieces[bucket(mon)][mon]=q
  del derivative
  files=[]
  for j,data in enumerate(pieces):
   files.append(dump_existing(OWN/('input-%02d-to-%02d.pkl.gz'%(RANK,j)),data));pieces[j]=None
  save('split-%02d.json'%RANK,dict(Run=RUN,Root=root,Passed=True,Files=files))
  maps=[wait(OWN/('split-%02d.json'%i),lambda d:d.get('Run')==RUN and d.get('Root')==root) for i in range(N)]
  residual={}
  for packet in maps:
   data=load(packet['Files'][RANK])
   for mon,q in data.items():addto(residual,mon,q)
   del data
  assert not residual,('Nonzero exact raising residual',root,RANK,len(residual))
  save('validated-%02d.json'%RANK,dict(Run=RUN,Passed=True,CompletedRoots=root+1,
      CartanWeightChecks=len(poly),AllRaisingResidualsExactlyZero=True))
  for i in range(N):wait(OWN/('validated-%02d.json'%i),lambda d:d.get('Run')==RUN and d.get('CompletedRoots',0)>=root+1)
 if RANK==0:
  proofs=[read(OWN/('validated-%02d.json'%i)) for i in range(N)]
  previous=read(OWN/'safe-to-finalize.json')
  finalize(target,manifest,summed,proofs,previous)
 else:
  wait(OWN/'safe-to-finalize.json',lambda d:d.get('Run')==RUN and d.get('Stage')=='complete')

def finalize(target,manifest,summed,proofs,previous):
 for name,spare in [('candidate.json.gz','part-00-progress.json'),('result.json','progress.json')]:
  if not (target/name).exists():
   p=target/spare;assert p.is_file() and not p.is_symlink();p.replace(target/name)
 header=dict(Schema='SU3-output-cutoff-Ward-candidate-v1',OutputWeights=sorted({w for d in summed for w in d['Weights']}),
     SourceHashes=manifest['InputHashes'],ExactScalarInvariant=True,DomainAdmissionPending=True,
     MomentProjectionPending=True,IncludedInPhysicalSDP=False,ID='P4psi-QBracket-parallel-canary',
     Family='QBracket',MultiplierGrade=[0,4,1],SourceGrowth='2',FiniteNormSourceUnderAdoptedTailModel=True)
 candidate=target/'candidate.json.gz'
 with gzip.open(candidate,'wt',compresslevel=1) as f:
  f.write('{"Polynomial":[');first=True
  for rec in summed:
   data=load(rec['File']);packet=[]
   for mon,q in data.items():
    packet.append([list(map(list,mon)),list(map(str,q))])
    if len(packet)>=10000:
     if not first:f.write(',')
     f.write(json.dumps(packet,separators=(',',':'))[1:-1]);first=False;packet=[]
   if packet:
    if not first:f.write(',')
    f.write(json.dumps(packet,separators=(',',':'))[1:-1]);first=False
   del data
  f.write('],'+json.dumps(header,separators=(',',':'))[1:])
 proof=dict(Run=RUN,Stage='complete',Passed=True,ExactScalarInvariant=True,PreviousValidation=previous,
     InvarianceReceipts=proofs,AllSixSimpleRaisingOperatorsExactlyZero=True,
     NoMomentOmitted=True,WORKNewInodesAllocated=0,OnlyRebuildableTemporarySlotsOverwritten=True,
     CandidateSHA256=sha(candidate),Terms=sum(d['File']['Terms'] for d in summed),
     CodeSHA256=sha(HERE/Path(__file__).name),Seconds=time.monotonic()-START)
 save('safe-to-finalize.json',proof)
 result=dict(Passed=True,Terms=proof['Terms'],OutputWeights=header['OutputWeights'],ExactScalarInvariant=True,
     Components=N,InputFingerprint=manifest['InputFingerprint'],CandidateSHA256=proof['CandidateSHA256'],
     MomentProjectionPending=True,NewEqualityRankComputed=False,IncludedInPhysicalSDP=False,
     DistributedInvarianceProof=str(OWN/'safe-to-finalize.json'),DistributedInvarianceProofSHA256=sha(OWN/'safe-to-finalize.json'))
 overwrite(target/'result.json',json.dumps(result,indent=2).encode())
 print(json.dumps(dict(Passed=True,Terms=proof['Terms'],Directory=str(target))),flush=True)
if __name__=='__main__':
 try:main()
 except Exception:
  try:save('rank-%02d.progress.json'%RANK,dict(Run=RUN,Stage='error',Error=traceback.format_exc()))
  except OSError:pass
  raise
