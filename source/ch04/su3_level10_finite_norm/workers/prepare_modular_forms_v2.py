"""Encode exact forms modulo a prime; retain their exact source and order."""
import fcntl,struct,traceback
from functools import lru_cache
from finite_form_common_v3 import *
started=time.monotonic();rank=int(os.environ.get('SLURM_PROCID','0'))
for p in [U/'modular',U/'modular/results']:p.mkdir(exist_ok=True)
p,s=primes()[0];assert p==1000033
@lru_cache(400000)
def qm(text):
 a,sep,b=text.partition('/');den=int(b) if sep else 1;assert den%p;return int(a)%p*pow(den%p,p-2,p)%p
def write(path,rows):
 tmp=path.with_name(path.name+'.%d.tmp'%os.getpid())
 with tmp.open('wb') as out:
  out.write(struct.pack('<I',len(rows)))
  for row in rows:
   v=[(j,(qm(q[0])+s*qm(q[1]))%p) for j,q in row['Entries']];v=[(j,q) for j,q in v if q]
   out.write(struct.pack('<I',len(v)));out.write(b''.join(struct.pack('<II',j,q) for j,q in v))
 os.replace(str(tmp),str(path))
try:
 if rank==0:
  ward=read(U/'results/ward.json');assert ward['Passed'] and sha(Path(ward['Path']))==ward['SHA256']
  with gzip.open(ward['Path'],'rt') as stream:data=json.load(stream)
  write(U/'modular/ward.bin',data['Forms'])
  obs=[dict(Label=['one'],Entries=[[0,['1','0']]]),dict(Label=['obs','R2'],Entries=[[426,['0','6']]]),dict(Label=['obs','K'],Entries=[[26,['0','1/9']]])]
  dumpgz(U/'forms/observables.json.gz',dict(Forms=obs));write(U/'modular/observables.bin',obs)
 for info in sorted([read(p) for p in (U/'results').glob('[0-9][0-9][0-9].json') if not read(p)['Empty']],key=lambda r:-Path(r['Path']).stat().st_size):
  bi=info['BlockIndex'];target=U/'modular/results'/('%03d.json'%bi)
  with target.with_suffix('.lock').open('a') as lock:
   try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
   except BlockingIOError:continue
   if target.exists():continue
   path=Path(info['Path']);assert sha(path)==info['SHA256']
   with gzip.open(path,'rt') as stream:data=json.load(stream)
   dest=U/'modular'/('%03d.bin'%bi);write(dest,data['Forms']);save(target,dict(Passed=True,BlockIndex=bi,Path=str(dest),SHA256=sha(dest),ExactSHA256=info['SHA256'],Forms=len(data['Forms'])))
 if rank==0:
  deadline=time.monotonic()+5400
  while len(list((U/'modular/results').glob('*.json')))<348:
   assert time.monotonic()<deadline;assert not list((U/'logs').glob('modular*.error.json'));time.sleep(2)
  rows=sorted([read(p) for p in (U/'modular/results').glob('*.json')],key=lambda r:r['BlockIndex']);assert len(rows)==348
  manifest=[dict(ModularPath=str(U/'modular/ward.bin'),ExactPath=str(U/'forms/ward.json.gz')),dict(ModularPath=str(U/'modular/observables.bin'),ExactPath=str(U/'forms/observables.json.gz'))]+[dict(ModularPath=r['Path'],ExactPath=str(U/'forms'/('%03d.json.gz'%r['BlockIndex']))) for r in rows]
  save(U/'modular/manifest.json',dict(Passed=True,Prime=p,Sqrt2Residue=s,Files=manifest));(U/'modular/manifest.txt').write_text('\n'.join(r['ModularPath'] for r in manifest)+'\n');print(json.dumps(dict(Passed=True,Files=len(manifest),Seconds=time.monotonic()-started)),flush=True)
except BaseException:save(U/'logs'/('modular%03d.error.json'%rank),dict(Error=traceback.format_exc()));raise
