"""Distribute the necessary inverse columns; verify each rational solve exactly."""
import fcntl,traceback
from flint import fmpq_mat,ctx
from finite_form_common_v3 import *
started=time.monotonic();rank=int(os.environ.get('SLURM_PROCID','0'));root=U/'inverse-columns-mt';ctx.threads=int(os.environ.get('SLURM_CPUS_PER_TASK','1'))
for p in [root,root/'results',root/'chunks',root/'groups']:p.mkdir(exist_ok=True)
def status(s,**kw):save(U/'logs'/('inverse-columns-mt%03d.json'%rank),dict(Stage=s,Seconds=time.monotonic()-started,**kw))
try:
 basis=read(U/'coordinate-basis.json');assert basis['Passed'] and sha(U/'basis-rows.json.gz')==basis['BasisSHA256']
 with gzip.open(U/'basis-rows.json.gz','rt') as s:rows=json.load(s)['Forms']
 cp=basis['ColumnSqrt2Powers'];rp=basis['RowSqrt2Powers'];tasks=[];small=[]
 for gi,g in enumerate(basis['Groups']):
  if len(g['Columns'])<1000:
   p=U/'inverse/results'/('%03d.json'%gi);d=read(p);assert d['Passed'] and sha(Path(d['Path']))==d['SHA256'];small.append(d);continue
  targets=[ri for ri in g['Rows'] if ri>=1312]
  for begin in range(0,len(targets),64):tasks.append((gi,begin,targets[begin:begin+64]))
 cache={}
 for gi,begin,targets in tasks:
  target=root/'results'/('g%03d-c%04d.json'%(gi,begin))
  with target.with_suffix('.lock').open('a') as lock:
   try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
   except BlockingIOError:continue
   if target.exists():continue
   other=U/'inverse-columns/results'/target.name
   if other.exists():save(target,read(other));continue
   g=basis['Groups'][gi];columns=g['Columns'];ci={j:k for k,j in enumerate(columns)};n=len(columns)
   if gi not in cache:
    status('building-column-solve-matrix',Group=gi,Order=n);B=fmpq_mat(n,n)
    for i,ri in enumerate(g['Rows']):
     for j,text in rows[ri]['Entries']:
      a,b=q2(text)
      if cp[j]==rp[ri]:assert not b;v=a
      elif cp[j]==0:assert not a;v=b
      else:assert not a;v=2*b
      B[i,ci[j]]=v
    cache[gi]=B
   B=cache[gi];ri_index={ri:i for i,ri in enumerate(g['Rows'])};right=fmpq_mat(n,len(targets))
   for k,ri in enumerate(targets):right[ri_index[ri],k]=1
   status('solving-inverse-columns',Group=gi,Begin=begin,Columns=len(targets),Order=n);solution=B.solve(right,algorithm='dixon');status('verifying-inverse-columns',Group=gi,Begin=begin,Columns=len(targets));assert B*solution==right
   path=root/'chunks'/('g%03d-c%04d.json.gz'%(gi,begin));data=[]
   for i,j in enumerate(columns):data.append(dict(Coordinate=j,Entries=[[ri,str(solution[i,k])] for k,ri in enumerate(targets) if solution[i,k]]))
   dumpgz(path,dict(Group=gi,Targets=targets,Inverse=data));save(target,dict(Passed=True,Group=gi,Begin=begin,Targets=targets,Path=str(path),SHA256=sha(path),ExactColumnEquationsVerified=True,Seconds=time.monotonic()-started));status('inverse-columns-complete',Group=gi,Begin=begin,Columns=len(targets))
 if rank==0:
  deadline=time.monotonic()+21000
  while len(list((root/'results').glob('*.json')))<len(tasks):
   for other in (U/'inverse-columns/results').glob('*.json'):
    target=root/'results'/other.name
    if not target.exists():save(target,read(other))
   assert time.monotonic()<deadline;assert not list((U/'logs').glob('inverse-columns-mt*.error.json'));time.sleep(2)
  allresults=[read(p) for p in (root/'results').glob('*.json')];assert len(allresults)==len(tasks) and all(d['Passed'] and d['ExactColumnEquationsVerified'] for d in allresults);groups=small[:]
  for gi,g in enumerate(basis['Groups']):
   if len(g['Columns'])<1000:continue
   inverse={j:[] for j in g['Columns']};seen=[]
   for result in sorted([d for d in allresults if d['Group']==gi],key=lambda d:d['Begin']):
    p=Path(result['Path']);assert sha(p)==result['SHA256']
    with gzip.open(p,'rt') as s:d=json.load(s)
    seen+=d['Targets']
    for row in d['Inverse']:inverse[row['Coordinate']]+=row['Entries']
   assert sorted(seen)==sorted(ri for ri in g['Rows'] if ri>=1312) and len(seen)==len(set(seen));path=root/'groups'/('%03d.json.gz'%gi);dumpgz(path,dict(Group=gi,Rows=g['Rows'],Columns=g['Columns'],Inverse=[dict(Coordinate=j,Entries=sorted(inverse[j])) for j in g['Columns']]))
   groups.append(dict(Passed=True,Group=gi,Order=len(g['Columns']),Path=str(path),SHA256=sha(path),NecessaryInverseColumnsOnly=True,ExactCoordinateRightInverseVerified=True))
  save(root/'result.json',dict(Passed=True,Groups=groups,RawMoments=N,FormRank=basis['FormRank'],BasisSHA256=basis['BasisSHA256'],ExactCoordinateRightInverseVerified=True,ExactInverseIdentityVerified=False,AllWardKernelCoordinatesSpanned=True,PhysicalAndGaugeColumnsOnly=True,Chunks=len(tasks),Seconds=time.monotonic()-started));print(json.dumps(dict(Passed=True,Chunks=len(tasks),Seconds=time.monotonic()-started)),flush=True)
except BaseException:save(U/'logs'/('inverse-columns-mt%03d.error.json'%rank),dict(Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
