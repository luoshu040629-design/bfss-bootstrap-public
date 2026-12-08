"""A strictly primal/dual interior seed for the trace-capped diagnostic.

At z=0 use tau below a Gershgorin lower bound. Dual matrices I/rows,
including the cap's scalar 1/rows, satisfy all exact dual equations:
the cap cancels the traces and sum_b tr(Y_b)=1.
This seed is NOT a witness for the original unshifted physical Gram.
"""
import fcntl,math,traceback
from flint import arb,ctx
from finite_form_common_v3 import *
ctx.prec=1536;started=time.monotonic();rank=int(os.environ.get('SLURM_PROCID','0'));root=U/'seed';root.mkdir(exist_ok=True)
for p in [root/'results',root/'logs']:p.mkdir(exist_ok=True)
def real(q):return arb(q[0])+arb(2).sqrt()*arb(q[1])
def dec(v):
 text=v.str(260,radius=False);assert (v-arb(text)).abs_upper()<(1+abs(v)).abs_upper()*arb('1e-250');return text
def constant_matrix(rec):
 p=Path(rec['ConstantsPath']);assert sha(p)==rec['ConstantsSHA256']
 with gzip.open(p,'rt') as s:d=json.load(s)
 n=d['Order'];a=[[arb(0) for _ in range(n)] for _ in range(n)]
 for i,j,text in d['Entries']:a[i][j]=a[j][i]=real(q2(text))
 return a
try:
 model=read(U/'strictness-input.json');assert model['Passed'] and model['TraceCap']==10**12
 if rank==0:
  norm=arb(0);trace=arb(0)
  for rec in model['BlockRecords'][:348]:
   a=constant_matrix(rec);norm=max(norm,max((sum((abs(v) for v in row),arb(0)).abs_upper() for row in a),default=arb(0)));trace+=sum((a[i][i] for i in range(len(a))),arb(0))
  trace_data={k:q2(q) for k,q in read(U/'trace.json')['Trace']};cap_exact=add((fmpq(model['TraceCap']),fmpq(0)),neg(trace_data.get(0,Z)));cap=real(cap_exact);assert cap>0,('trace at zero exceeds cap; a different initial z is required',cap.str(50))
  power=max(1,math.ceil(float(norm.log()/arb(2).log()))+1 if norm>0 else 1)
  while not arb(2)**power>norm:power+=1
  tau=-(2**power);rows=sum(model['Orders'][:348]);w=fmpq(1,rows)
  plan=dict(Passed=True,Tau=str(tau),TauPowerTwo=power,NativeGramRows=rows,DualWeight=str(w),InitialNativeTrace=trace.str(100),InitialCap=cap.str(100),CapExact=ser(cap_exact),OriginalGramInfinityNormUpper=norm.str(100),InputSHA256=sha(U/'strictness-input.json'),StrictnessDiagnosticOnly=True,OriginalPhysicalFeasibilityCertified=False)
  save(root/'plan.json',plan);(root/'x.txt').write_text('5339 1\n'+'0\n'*5338+str(tau)+'\n');(root/'block_timings').write_text('\n'.join(str(n*n) for n in model['Orders'])+'\n')
 else:
  deadline=time.monotonic()+300
  while not (root/'plan.json').exists():assert time.monotonic()<deadline;time.sleep(.2)
 plan=read(root/'plan.json');assert plan['Passed'] and plan['InputSHA256']==sha(U/'strictness-input.json');tau=arb(plan['Tau']);w=arb(fmpq(plan['DualWeight']));cap=real(q2(plan['CapExact']))
 for rec in sorted(model['BlockRecords'],key=lambda r:-r['SolverOrder']):
  bi=rec['BlockIndex'];target=root/'results'/('%03d.json'%bi)
  with target.with_suffix('.lock').open('a') as lock:
   try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
   except BlockingIOError:continue
   if target.exists():continue
   n=rec['SolverOrder'];a=constant_matrix(rec) if bi<348 else [[cap]]
   if bi<348:
    for i in range(n):a[i][i]-=tau
   # Gershgorin intervals prove positive definiteness of the exported seed.
   margin=min(a[i][i]-sum((abs(a[i][j]) for j in range(n) if i!=j),arb(0)) for i in range(n));assert margin>n*(1+max(abs(v) for row in a for v in row)).abs_upper()*arb('1e-250')
   files={}
   for prefix in ['X','Y']:
    path=root/('%s_matrix_%d.txt'%(prefix,bi))
    with path.open('w') as stream:
     stream.write('%d %d\n'%(n,n))
     for i in range(n):stream.write(' '.join(dec(a[i][j] if prefix=='X' else w if i==j else arb(0)) for j in range(n))+'\n')
    files[path.name]=sha(path)
   save(target,dict(Passed=True,BlockIndex=bi,Order=n,GershgorinPositiveLower=margin.str(80),Files=files))
 if rank==0:
  deadline=time.monotonic()+1800
  while len(list((root/'results').glob('*.json')))<349:
   assert time.monotonic()<deadline;assert not list((root/'logs').glob('*.error.json'));time.sleep(.2)
  results=[read(p) for p in (root/'results').glob('*.json')];assert all(r['Passed'] for r in results);files={k:v for r in results for k,v in r['Files'].items()};files.update({n:sha(root/n) for n in ['x.txt','block_timings']})
  save(root/'manifest.json',dict(Passed=True,InputSHA256=plan['InputSHA256'],Files=files,AllSeedXStrictlyPositive=True,AllSeedYStrictlyPositive=True,ExactDualTraceCancellationProved=True,InitialTau=plan['Tau'],OriginalUnshiftedGramFeasible=False,Seconds=time.monotonic()-started));print(json.dumps(dict(Passed=True,Files=len(files),InitialTau=plan['Tau'])),flush=True)
except BaseException:save(root/'logs'/('%03d.error.json'%rank),dict(Error=traceback.format_exc()));raise
