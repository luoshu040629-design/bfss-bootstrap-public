"""Exact rational inverse after the sqrt(2) gauge, one connected component at a time."""
import fcntl,traceback
from flint import fmpq_mat
from finite_form_common_v3 import *
started=time.monotonic();rank=int(os.environ.get('SLURM_PROCID','0'))
for p in [U/'inverse',U/'inverse/results']:p.mkdir(exist_ok=True)
def status(s,**kw):save(U/'logs'/('inverse%03d.json'%rank),dict(Stage=s,Seconds=time.monotonic()-started,**kw))
try:
 basis=read(U/'coordinate-basis.json');assert basis['Passed'];assert sha(U/'basis-rows.json.gz')==basis['BasisSHA256']
 with gzip.open(U/'basis-rows.json.gz','rt') as s:rows=json.load(s)['Forms']
 cp=basis['ColumnSqrt2Powers'];rp=basis['RowSqrt2Powers'];groups=list(enumerate(basis['Groups']))
 for gi,g in sorted(groups,key=lambda it:-len(it[1]['Columns'])):
  target=U/'inverse/results'/('%03d.json'%gi)
  with target.with_suffix('.lock').open('a') as lock:
   try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
   except BlockingIOError:continue
   if target.exists():continue
   columns=g['Columns'];ci={j:k for k,j in enumerate(columns)};n=len(columns);B=fmpq_mat(n,n);status('building-exact-form-matrix',Group=gi,Order=n)
   for i,ri in enumerate(g['Rows']):
    for j,text in rows[ri]['Entries']:
     a,b=q2(text)
     if cp[j]==rp[ri]:assert not b;v=a
     elif cp[j]==0:assert not a;v=b
     else:assert not a;v=2*b
     B[i,ci[j]]=v
   status('inverting-exact-form-matrix',Group=gi,Order=n);inverse=B.inv();status('verifying-exact-inverse',Group=gi,Order=n);assert B*inverse==fmpq_mat(n,n,[int(i==j) for i in range(n) for j in range(n)])
   path=U/'inverse'/('%03d.json.gz'%gi);data=[]
   for i,j in enumerate(columns):
    data.append(dict(Coordinate=j,Entries=[[ri,str(inverse[i,k])] for k,ri in enumerate(g['Rows']) if inverse[i,k]]))
   dumpgz(path,dict(Group=gi,Rows=g['Rows'],Columns=columns,Inverse=data));save(target,dict(Passed=True,Group=gi,Order=n,Path=str(path),SHA256=sha(path),NonzeroInverseCoefficients=sum(len(r['Entries']) for r in data),ExactInverseIdentityVerified=True,Seconds=time.monotonic()-started));status('exact-inverse-complete',Group=gi,Order=n)
 if rank==0:
  deadline=time.monotonic()+24000
  while len(list((U/'inverse/results').glob('*.json')))<len(groups):
   assert time.monotonic()<deadline;assert not list((U/'logs').glob('inverse*.error.json'));time.sleep(2)
  results=[read(p) for p in (U/'inverse/results').glob('*.json')];assert all(r['Passed'] for r in results)
  save(U/'inverse/result.json',dict(Passed=True,Groups=results,RawMoments=N,FormRank=basis['FormRank'],BasisSHA256=basis['BasisSHA256'],ExactInverseIdentityVerified=True,Seconds=time.monotonic()-started));print(json.dumps(dict(Passed=True,Groups=len(groups),Seconds=time.monotonic()-started)),flush=True)
except BaseException:save(U/'logs'/('inverse%03d.error.json'%rank),dict(Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
