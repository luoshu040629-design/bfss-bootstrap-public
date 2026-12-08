"""Independently replay exact finite Gram forms, without old Ward elimination."""
import fcntl,traceback
from collections import defaultdict
from functools import lru_cache
from finite_form_common_v2 import *
import finite_ward_admission as A
started=time.monotonic();rank=int(os.environ.get('SLURM_PROCID','0'))
for p in [U,U/'forms',U/'logs',U/'results']:p.mkdir(exist_ok=True)
def status(s,**kw):save(U/'logs'/('extract%03d.json'%rank),dict(Stage=s,Seconds=time.monotonic()-started,**kw))
@lru_cache(200000)
def parse(q):return tuple(fmpq(x) for x in q)
try:
 cfg=read(F/'config.json');model=read(D/'exact-reduced-pencil/index.json');original=read(R/'gram-contraction-plan.json');packets=read(D/'original-Gram-packets/index.json');assert packets['Passed'] and packets['NonzeroCoefficients']==86538121
 chart=read(S/'chart.json');assert chart['SafeKernelSpanCompleteFromExactRankGap'] and chart['FiniteOuterEqualityRank']==1312
 records={b['OriginalBlockIndex']:b for b in cfg['BlockRecords']}
 if rank==0:
  plan=A.build_plan();src=read(D/'global-Ward/assembly-result.json');p=R/src['Path'];assert sha(p)==src['SHA256'];rows=[{} for _ in plan['NewRows']]
  status('extracting-finite-Ward-forms',Rows=len(rows))
  with gzip.open(p,'rt') as s:
   next(s)
   for line in s:
    d=json.loads(line);j=d['Column']
    for old,text in d['Entries']:
     q=parse(tuple(text))
     for ni,weight in plan['Reverse'].get(old,[]):accumulate(rows[ni],j,mul(q,q2(weight)))
  path=U/'forms/ward.json.gz';dumpgz(path,dict(Forms=[dict(Label=['ward',i],Entries=[[j,ser(q)] for j,q in sorted(row.items())]) for i,row in enumerate(rows)]));save(U/'results/ward.json',dict(Passed=True,Path=str(path),SHA256=sha(path),Rows=len(rows),SourceSHA256=src['SHA256'],ExactRank=1312));del rows
 for packet in sorted(packets['Artifacts'],key=lambda p:-(R/p['Path']).stat().st_size):
  bi=packet['BlockIndex'];target=U/'results'/('%03d.json'%bi)
  with (U/'results'/('%03d.lock'%bi)).open('a') as lock:
   try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
   except BlockingIOError:continue
   if target.exists():continue
   if bi not in records:save(target,dict(Passed=True,BlockIndex=bi,Empty=True,Forms=0));continue
   rec=records[bi];n=rec['RetainedOrder'];principal=rec['Projection']['OldPrincipalRows'] if not rec['IdentityProjection'] else model['Blocks'][bi]['OriginalPrincipalRows'];Q=defaultdict(list)
   if rec['IdentityProjection']:
    for i,j in enumerate(principal):Q[j].append((i,ONE))
   else:
    for i,j,text in rec['Projection']['Entries']:Q[principal[j]].append((i,q2(text)))
   rows=defaultdict(dict);path=R/packet['Path'];assert sha(path)==packet['SHA256'];status('extracting-finite-Gram',Block=bi,Order=n)
   with gzip.open(path,'rt') as s:
    next(s)
    for line in s:
     d=json.loads(line);col=d['Coordinate']
     for i,j,text in d['Entries']:
      if i not in Q or j not in Q:continue
      q=parse(tuple(text))
      for a,c in Q[i]:
       for b,e in Q[j]:
        if a>b:continue
        v=mul4(q,mul(c,e)+Z)
        for part in range(2):
         if v[2*part:2*part+2]!=Z:accumulate(rows[a,b,part],col,v[2*part:2*part+2])
   assert all(not row for (i,j,part),row in rows.items() if i==j and part==1),'nonzero imaginary diagonal after exact summation'
   data=[dict(Label=['entry',bi,i,j,part],Entries=[[c,ser(q)] for c,q in sorted(row.items())]) for (i,j,part),row in sorted(rows.items()) if row]
   out=U/'forms'/('%03d.json.gz'%bi);dumpgz(out,dict(Block=bi,Order=n,Forms=data));save(target,dict(Passed=True,BlockIndex=bi,SolverBlockIndex=rec['BlockIndex'],Empty=False,Order=n,Forms=len(data),Coefficients=sum(len(r['Entries']) for r in data),Path=str(out),SHA256=sha(out),RawPacketSHA256=packet['SHA256'],NoOldEqualityEliminationUsed=True));status('finite-Gram-complete',Block=bi,Forms=len(data));del data,rows
 if rank==0:
  deadline=time.monotonic()+5400
  while len(list((U/'results').glob('[0-9][0-9][0-9].json')))<353:
   assert time.monotonic()<deadline;assert not list((U/'logs').glob('*.error.json'));time.sleep(2)
  results=[read(p) for p in (U/'results').glob('[0-9][0-9][0-9].json')];assert all(r['Passed'] for r in results)
  save(U/'extraction.json',dict(Passed=True,RawMoments=N,Blocks=353,NonemptyBlocks=348,Forms=sum(r['Forms'] for r in results),Coefficients=sum(r.get('Coefficients',0) for r in results),Ward=read(U/'results/ward.json'),BlocksData=sorted(results,key=lambda r:r['BlockIndex']),ChartSHA256=sha(S/'chart.json'),Seconds=time.monotonic()-started));print(json.dumps(dict(Passed=True,Seconds=time.monotonic()-started)),flush=True)
except BaseException:save(U/'logs'/('extract%03d.error.json'%rank),dict(Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
