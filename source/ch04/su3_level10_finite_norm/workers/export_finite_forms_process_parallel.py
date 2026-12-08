"""Exact change to independent finite forms, then a trace-capped strictness SDP."""
import fcntl,traceback,multiprocessing
from collections import defaultdict
from flint import fmpq_mat,arb,ctx
from finite_form_common_v3 import *
ctx.prec=1536;ctx.threads=1;started=time.monotonic();rank=int(os.environ.get('SLURM_PROCID','0'))+int(os.environ.get('FINITE_EXPORT_OFFSET','0'))
for p in [U/'pencil',U/'export',U/'export/results',U/'export/blocks']:p.mkdir(exist_ok=True)
def status(s,**kw):save(U/'logs'/('export-par%03d.json'%rank),dict(Stage=s,Seconds=time.monotonic()-started,**kw))
def dec(q):
 v=arb(q[0])+arb(2).sqrt()*arb(q[1]);text=v.str(260,radius=False)
 assert (v-arb(text)).abs_upper()<(1+abs(v)).abs_upper()*arb('1e-250')
 return text

_PAR_INPUT=None
PAR_WORKERS=max(1,int(os.environ.get('SLURM_CPUS_PER_TASK','1'))-2)
def product_tile(bounds):
 left,invrows,cols,targets=_PAR_INPUT;begin,end=bounds;chosen=targets[begin:end];right=fmpq_mat(len(cols),len(chosen))
 for i,j in enumerate(cols):
  row=invrows[j]
  for k,bj in enumerate(chosen):
   v=row.get(bj)
   if v:right[i,k]=v
 result=left*right;out=[]
 for i in range(result.nrows()):
  for k,bj in enumerate(chosen):
   v=result[i,k]
   if v:out.append((i,bj,str(v)))
 return out

def exact_product_tiles(left,invrows,cols,targets,force=False):
 global _PAR_INPUT
 _PAR_INPUT=(left,invrows,cols,targets);tiles=[(begin,min(begin+32,len(targets))) for begin in range(0,len(targets),32)]
 if not force and (PAR_WORKERS==1 or left.nrows()*len(cols)*len(targets)<2000000):
  for bounds in tiles:
   for rec in product_tile(bounds):yield rec
 else:
  # The parent has one FLINT thread before fork; children share read-only inverse
  # limbs and construct only a 32-column right factor, bounding extra RAM.
  with multiprocessing.get_context('fork').Pool(min(PAR_WORKERS,len(tiles))) as pool:
   for result in pool.imap_unordered(product_tile,tiles,chunksize=1):
    for rec in result:yield rec
 _PAR_INPUT=None

def transform(source,tag,basis,inverses,gi_for_col):
 rows=forms(source);out=[{} for _ in rows];cp=basis['ColumnSqrt2Powers'];rp=basis['RowSqrt2Powers'];split=defaultdict(lambda:[defaultdict(dict),defaultdict(dict)])
 for ri,(label,row) in enumerate(rows):
  for j,(a,b) in row.items():
   if cp[j]:a,b=2*b,a
   gi=gi_for_col[j]
   if a:split[gi][0][ri][j]=a
   if b:split[gi][1][ri][j]=b
 for gi,parts in split.items():
  invrows=inverses[gi]
  for part,data in enumerate(parts):
   active=sorted(data)
   for start in range(0,len(active),128):
    batch=active[start:start+128];cols=sorted(set().union(*(set(data[ri]) for ri in batch)));targets=sorted(set().union(*(set(invrows[j]) for j in cols)));cindex={j:i for i,j in enumerate(cols)};tindex={j:i for i,j in enumerate(targets)}
    if not targets:continue
    left=fmpq_mat(len(batch),len(cols))
    for i,ri in enumerate(batch):
     for j,q in data[ri].items():left[i,cindex[j]]=q
    status('changing-to-finite-form-coordinates',Block=tag,Group=gi,Part=part,Batch=start,Rows=len(active),ProductShape=[len(batch),len(cols),len(targets)])
    for i,bj,text in exact_product_tiles(left,invrows,cols,targets):
     v=fmpq(text)
     q=((v,fmpq(0)) if part==0 else (fmpq(0),v)) if rp[bj]==0 else ((fmpq(0),v/2) if part==0 else (v,fmpq(0)))
     accumulate(out[batch[i]],bj,q)
  del parts
 return rows,out
try:
 basis=read(U/'coordinate-basis.json');proof=read(U/'chosen-inverse.json');assert proof['Passed'] and (proof.get('ExactInverseIdentityVerified') or proof.get('ExactCoordinateRightInverseVerified')) and proof['BasisSHA256']==basis['BasisSHA256'];formrank=basis['FormRank'];m=basis['PhysicalVariables'];assert m==5338 and formrank==6652
 inverses={};gi_for_col={}
 for info in proof['Groups']:
  p=Path(info['Path']);assert sha(p)==info['SHA256']
  with gzip.open(p,'rt') as s:d=json.load(s)
  inverses[d['Group']]={r['Coordinate']:{i:fmpq(q) for i,q in r['Entries'] if i>=1312} for r in d['Inverse']}
  for j in d['Columns']:gi_for_col[j]=d['Group']
 if rank==0:
  gi=next(g for g in inverses if len(inverses[g])>=64);invrows=inverses[gi];cols=sorted(invrows)[:64];targets=sorted(set().union(*(set(invrows[j]) for j in cols)))[:64];left=fmpq_mat(8,len(cols));right=fmpq_mat(len(cols),len(targets))
  for i in range(8):
   for j in range(len(cols)):left[i,j]=(i+2*j)%7-3
  for i,j in enumerate(cols):
   for k,bj in enumerate(targets):right[i,k]=invrows[j].get(bj,fmpq(0))
  expected=left*right;got={(i,bj):fmpq(v) for i,bj,v in exact_product_tiles(left,invrows,cols,targets,force=True)}
  assert all(expected[i,k]==got.get((i,bj),fmpq(0)) for i in range(8) for k,bj in enumerate(targets))
  save(U/'export/process-tiles-validation.json',dict(Passed=True,ExactTiledProductMatchesUnsplit=True,Rows=8,Columns=len(cols),Targets=len(targets),Workers=PAR_WORKERS))
 cfg=read(F/'config.json');extraction=read(U/'extraction.json')
 with gzip.open(U/'basis-rows.json.gz','rt') as stream:selected_labels={tuple(row['Label']):i for i,row in enumerate(json.load(stream)['Forms']) if row['Label'][0]=='entry'}
 if rank==0:
  rank_path=F/'finite-ward-exact-gaps-v1/result.json';rank_proof=read(rank_path);assert rank_proof['Passed'] and rank_proof['ExactRankGapCertified'] and rank_proof['FiniteOuterExactRank']==1312
  save(U/'export/ward.json',dict(Passed=True,Rows=13014,AllFiniteWardRowsExactlyReplayed=False,AllFiniteWardRowsCertifiedByExactSpan=True,ExactWardRank=1312,IndependentSelectedWardRows=1312,RankCertificateSHA256=sha(rank_path),BasisSHA256=basis['BasisSHA256']))
 for rec in sorted(cfg['BlockRecords'],key=lambda r:-Path(extraction['BlocksData'][r['OriginalBlockIndex']]['Path']).stat().st_size):
  bi=rec['BlockIndex'];obi=rec['OriginalBlockIndex'];target=U/'export/results'/('%03d.json'%bi)
  with target.with_suffix('.lock').open('a') as lock:
   try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
   except BlockingIOError:continue
   if target.exists():continue
   source=U/'forms'/('%03d.json.gz'%obi);assert sha(source)==extraction['BlocksData'][obi]['SHA256'];rows,out=transform(source,obi,basis,inverses,gi_for_col);assert all(all(j<formrank for j in row) for row in out),'a finite Gram form depends on a discarded moment gauge'
   for (label,_),row in zip(rows,out):
    if tuple(label) in selected_labels:assert row=={selected_labels[tuple(label)]:ONE},('selected coordinate does not map to itself',label)
   entries={};trace={};param_entries={};param_imaginary=[];r=rec['RetainedOrder'];n=rec['SolverOrder'];phases=rec['OldBlock']['ExactDiagonalPhase'] if rec['IdentityProjection'] and rec['OldBlock']['RealSymmetric'] else [0]*r
   for (label,raw),row in zip(rows,out):
    _,_,i,j,part=label;p=(phases[j]-phases[i])%4;sgn=1
    if p==1:part,sgn=1-part,1 if part==0 else -1
    elif p==2:sgn=-1
    elif p==3:part,sgn=1-part,-1 if part==0 else 1
    parameter=row.get(1313,Z);parameter=neg(parameter) if sgn<0 else parameter
    if n==r and part==1 and parameter!=Z:param_imaginary.append([i,j,ser(parameter)])
    affine={}
    for k,q in row.items():
     if sgn<0:q=neg(q)
     if k==1312:accumulate(affine,0,q)
     elif k==1313:accumulate(affine,0,mul(q,(fmpq(243,20),fmpq(0))))
     else:assert 1314<=k<formrank;accumulate(affine,k-1313,q)
    if n==r:assert part==0 or not affine,('real block acquired an imaginary coefficient',bi)
    if n==r:positions=[(i,j,1)] if part==0 else []
    elif part==0:positions=[(i,j,1),(r+i,r+j,1)]
    else:positions=[(i,r+j,-1),(j,r+i,1)] if i!=j else []
    for a,b,sign in positions:
     assert a<=b
     entries[a,b]={k:(q if sign==1 else neg(q)) for k,q in affine.items()}
     if parameter!=Z:param_entries[a,b]=parameter if sign==1 else neg(parameter)
     if a==b:
      for k,q in entries[a,b].items():accumulate(trace,k,q)
   exact=U/'pencil'/('%03d.json.gz'%bi);dumpgz(exact,dict(Block=bi,OriginalBlock=obi,Order=n,Entries=[[i,j,[[k,ser(q)] for k,q in sorted(row.items())]] for (i,j),row in sorted(entries.items()) if row],CoordinateConvention='actual selected real finite forms; Ward=0, I=1, R2=243/20'))
   constants=U/'pencil'/('%03d.constants.json.gz'%bi);dumpgz(constants,dict(Block=bi,Order=n,Entries=[[i,j,ser(row[0])] for (i,j),row in sorted(entries.items()) if 0 in row]))
   parameter_path=U/'pencil'/('%03d.R2-parameter.json.gz'%bi);parameter_trace=Z
   for (i,j),q in param_entries.items():
    if i==j:parameter_trace=add(parameter_trace,q)
   dumpgz(parameter_path,dict(Block=bi,Order=n,Entries=[[i,j,ser(q)] for (i,j),q in sorted(param_entries.items())],RealBlockImaginaryHermitian=param_imaginary,PromotionNeededForOtherX2=bool(param_imaginary),TraceR2=ser(parameter_trace),BaselineR2='243/20'))
   native=U/'export/blocks'/('%03d.dat-s.gz'%bi);count=0
   with gzip.open(native,'wt',compresslevel=1) as stream:
    for (i,j),row in sorted(entries.items()):
     for k,q in sorted(row.items()):stream.write('%d %d %d %d %s\n'%(k,bi+1,i+1,j+1,dec(neg(q) if k==0 else q)));count+=1
    for i in range(n):stream.write('%d %d %d %d -1\n'%(m+1,bi+1,i+1,i+1));count+=1
   save(target,dict(Passed=True,BlockIndex=bi,OriginalBlockIndex=obi,SolverOrder=n,Path=str(native),SHA256=sha(native),Bytes=native.stat().st_size,ExactPath=str(exact),ExactSHA256=sha(exact),ConstantsPath=str(constants),ConstantsSHA256=sha(constants),R2ParameterPath=str(parameter_path),R2ParameterSHA256=sha(parameter_path),TraceR2=ser(parameter_trace),PromotionNeededForOtherX2=bool(param_imaginary),Records=count,Trace=[[k,ser(q)] for k,q in sorted(trace.items())],FiniteFormsGaugeIndependent=True,RawSourceSHA256=sha(source),Seconds=time.monotonic()-started));status('strictness-block-exported',Block=bi,Records=count)
 if rank==0:
  deadline=time.monotonic()+24000
  while len(list((U/'export/results').glob('*.json')))<348:
   assert time.monotonic()<deadline;assert not list((U/'logs').glob('export*.error.json'));time.sleep(2)
  rows=[read(U/'export/results'/('%03d.json'%i)) for i in range(348)];assert all(r['Passed'] and r['FiniteFormsGaugeIndependent'] for r in rows);assert read(U/'export/ward.json')['AllFiniteWardRowsCertifiedByExactSpan'];trace={}
  for row in rows:
   for k,q in row['Trace']:accumulate(trace,k,q2(q))
  save(U/'trace.json',dict(Trace=[[k,ser(q)] for k,q in sorted(trace.items())],NativeRealifiedTrace=True))
  shared_trace_r2=Z
  for row in rows:shared_trace_r2=add(shared_trace_r2,q2(row['TraceR2']))
  save(U/'shared-point-model.json',dict(Passed=True,PointIndependentBasis=True,PointIndependentInverse=True,BaselineX2='9/20',BaselineR2='243/20',PhysicalVariables=m,Blocks=rows,TraceR2=ser(shared_trace_r2),TraceConstantBaseline=ser(trace.get(0,Z)),BasisSHA256=basis['BasisSHA256'],CoordinateInverseSHA256=sha(U/'chosen-inverse.json'),AllVariableCoefficientsReusable=True,RequiresPromotionForOtherX2=sum(row['PromotionNeededForOtherX2'] for row in rows)))
  cap=10**12;caprow={k:neg(q) for k,q in trace.items()};accumulate(caprow,0,(fmpq(cap),fmpq(0)));native=U/'export/blocks/348.dat-s.gz'
  with gzip.open(native,'wt',compresslevel=1) as s:
   for k,q in sorted(caprow.items()):s.write('%d 349 1 1 %s\n'%(k,dec(neg(q) if k==0 else q)))
  rows.append(dict(Passed=True,BlockIndex=348,SolverOrder=1,Path=str(native),SHA256=sha(native),Bytes=native.stat().st_size,TraceCap=cap))
  orders=[r['SolverOrder'] for r in rows];header=U/'header.gz'
  with gzip.open(header,'wt',compresslevel=1) as s:s.write('* sdpb.objectiveConst 0\n%d\n349\n%s\n%s\n'%(m+1,' '.join(map(str,orders)),' '.join(['0']*m+['-1'])))
  save(U/'coordinate-equivalence.json',dict(Passed=True,WardRank=1312,FormRank=formrank,PhysicalVariables=m,AllFiniteWardRowsExactlyReplayed=False,AllFiniteWardRowsCertifiedByExactSpan=True,AllFiniteGramFormsExactlyReexpressed=True,AllFiniteFormsGaugeIndependent=True,ExactInverseIdentityVerified=bool(proof.get('ExactInverseIdentityVerified')),ExactCoordinateRightInverseVerified=True,OldPhysicalDomainAssumptionsUnchanged=True,PhysicalStateExistenceCertified=False,BasisSHA256=basis['BasisSHA256'],Seconds=time.monotonic()-started))
  save(U/'strictness-input.json',dict(Passed=True,Objective='maximize tau; minimize -tau',Formula='M_b(z)-tau I >= 0; sum_b tr M_b(z) <= 1e12',Variables=m+1,PhysicalVariables=m,TauOneBasedIndex=m+1,Blocks=349,Orders=orders,Header=dict(Path=str(header),SHA256=sha(header),Bytes=header.stat().st_size),BlockRecords=rows,TraceCap=cap,Point='0.450',R2Exact='243/20',PrecisionBits=768,CoordinateEquivalenceSHA256=sha(U/'coordinate-equivalence.json'),NumericalBoundCertified=False,Seconds=time.monotonic()-started));print(json.dumps(dict(Passed=True,Variables=m+1,TraceCap=cap,Seconds=time.monotonic()-started)),flush=True)
except BaseException:save(U/'logs'/('export-par%03d.error.json'%rank),dict(Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
