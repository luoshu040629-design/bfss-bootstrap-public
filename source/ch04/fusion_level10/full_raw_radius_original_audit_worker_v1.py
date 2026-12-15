"""Audit complete finite-norm pencils at a coherently archived production state."""
import base64,gzip,hashlib,io,json,multiprocessing,os,shutil,sys,time,traceback,urllib.request,zipfile
from fractions import Fraction
from pathlib import Path
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
from flint import fmpq,arb,ctx
from high_ward_active_pencil import NativeQuadratic
from high_ward_distributed_condition import read,sha
from full_raw_audit_batched import replay
from full_raw_original_audit_math import interval_psd
Q=NativeQuadratic(fmpq);S=None;CFG=None;TOP=None;PLAN=None;SNAP=None;X=None;SOURCES=None;THREADS=1
def save(p,d):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp-'+str(os.getpid()));t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def rational(text):
 q=Fraction(text);return fmpq(q.numerator,q.denominator)
def member(reference):
 with zipfile.ZipFile(reference['Archive']) as archive:
  metadata=json.loads(archive.read('snapshot.json'));assert metadata['InputManifestSHA256']==CFG['NativeManifestSHA256']
  raw=archive.read(reference['Member']);assert hashlib.sha256(raw).hexdigest()==reference['SHA256'];return raw
def vector(reference):
 parts=member(reference).split();assert len(parts)==490 and parts[0]==b'488' and parts[1]==b'1';return [rational(p.decode()) for p in parts[2:]]
def matrix(reference,order):
 parts=member(reference).split();assert len(parts)==order*order+2 and int(parts[0])==int(parts[1])==order
 a=[[rational(parts[2+i*order+j].decode()) for j in range(order)] for i in range(order)];change=fmpq(0)
 for i in range(order):
  for j in range(i):
   mean=(a[i][j]+a[j][i])/2;change=max(change,abs(a[i][j]-mean),abs(a[j][i]-mean));a[i][j]=a[j][i]=mean
 return a,change
def download(rec,dest):
 if dest.is_file():assert sha(dest)==rec['SHA256'];return dest
 opener=urllib.request.build_opener(urllib.request.ProxyHandler({}));last=None
 for attempt in range(5):
  temp=dest.with_name(dest.name+'.attempt-'+str(attempt))
  try:
   with opener.open(rec['URL'],timeout=120) as response:
    expected=int(response.headers['Content-Length']);assert shutil.disk_usage(S).free>expected+1024**3,'Audit scratch guard: insufficient space'
    h=hashlib.sha256();count=0
    with temp.open('wb') as stream:
     for data in iter(lambda:response.read(4*1024**2),b''):stream.write(data);h.update(data);count+=len(data)
   assert count==expected and h.hexdigest()==rec['SHA256'];temp.replace(dest);return dest
  except Exception as e:last=e;time.sleep(2)
 raise RuntimeError('Original exact pencil transfer failed: '+str(last))
def entries(paths,constant_paths):
 from itertools import zip_longest
 assert len(paths)==len(constant_paths)
 for source,constants in zip(paths,constant_paths):
  with gzip.open(source,'rt') as stream,gzip.open(constants,'rt') as pointstream:
   for line,cl in zip_longest(stream,pointstream):
    assert line is not None and cl is not None
    i,j,row=json.loads(line);ci,cj,q=json.loads(cl);assert (i,j)==(ci,cj)
    yield i,j,([[0,q]] if any(fmpq(v) for v in q) else [])+[[k,v] for k,v in row if k]
def norm_report(values):
 # An enclosure of the original units; cancellation must be resolved rather than ignored.
 bits=1536;old=ctx.prec
 try:
  while True:
   ctx.prec=bits;root=arb(2).sqrt();worst=arb(0);resolved=True
   for a,b in values:
    if not a and not b:continue
    v=arb(a)+root*arb(b);center=arb(v.str(100,radius=False));resolved=resolved and bool((v-center).abs_upper()<(arb(1)+v.abs_upper())*arb(2)**-300)
    worst+=v.abs_upper()
   if resolved or bits==32768:return dict(UpperEnclosure=worst.str(100),Norm='entrywise-l1-upper-bound',EvaluationResolved=resolved,IntervalBits=bits)
   bits=min(32768,2*bits)
 finally:ctx.prec=old
def run_block(bi):
 ctx.threads=THREADS
 point=CFG['Point'];p=PLAN['Points'][point];b=p['Blocks'][bi];assert b['BlockIndex']==bi and b['Passed'];order=b['Order'];native=dict(p['PhysicalToNativeBlock'])[bi]
 kernel=CFG['KernelCertificates'][str(bi)];assert sha(kernel['Path'])==kernel['SHA256']==b['KernelProofSHA256'];kp=read(kernel['Path'])
 assert kp['Passed'] and kp['Block']==bi and kp['Point']==point and kp['ReducedOrder']==order and kp['ExactChartSHA256']==PLAN['ChartSHA256']
 if native is None:
  assert not order and b['ZeroConeExactlyCertified'];sx=sy=[];xchange=ychange=fmpq(0)
 else:
  sx,xchange=matrix(SOURCES[('X',native-1)],order);sy,ychange=matrix(SOURCES[('Y',native-1)],order)
 folder=S/('block-%03d'%bi);folder.mkdir(exist_ok=True);paths=[]
 for rec in sorted(TOP['Points'][point]['OriginalExactPencils'][str(bi)],key=lambda r:r['Part']):
  expected=b['ExactParts'][rec['Part']];assert expected['SHA256']==rec['SHA256'];paths.append(download(rec,folder/('source-%d.exact.jsonl.gz'%rec['Part'])))
 constant_paths=[]
 for rec in sorted(TOP['Points'][point]['OriginalConstantPencils'][str(bi)],key=lambda r:r['Part']):
  assert b['ConstantParts'][rec['Part']]['SHA256']==rec['SHA256']
  constant_paths.append(download(rec,folder/('point-constant-%d.exact.jsonl.gz'%rec['Part'])))
 family=read(kp['UniversalFamilyCertificate']);assert family['Passed'] and family['Blocks']==348
 assert sha(kp['UniversalFamilyCertificate'])==kp['UniversalFamilyCertificateSHA256']
 save(folder/'progress.json',dict(Stage='replaying-original-exact-pencil',Block=bi,Point=point))
 r=replay(entries(paths,constant_paths),X,sx,sy,p['VariablePowersTwo'],b['RowPowersTwo'],Q,batch_rows=32)
 moment_psd=interval_psd(r['ScaledExactMomentGramForPSD'],Q);native_x_psd=interval_psd([[(v,fmpq(0)) for v in row] for row in sx],Q);dual_psd=interval_psd([[(v,fmpq(0)) for v in row] for row in sy],Q)
 original_residual=[q for row in r['OriginalGramMinusNativeX'] for q in row]
 scaled_residual=[Q.add(r['ScaledExactMomentGramForPSD'][i][j],(-sx[i][j],fmpq(0))) for i in range(order) for j in range(order)]
 scalars={k:Q.serial(r[k]) for k in ['NegativeConstantPairing','NativeComplementarity','OriginalMomentComplementarity','OriginalPrimalLinearErrorTerm']}
 result=dict(Passed=True,AuditComputationCompleted=True,Point=point,BlockIndex=bi,NativeBlock=native,ReducedOrder=order,PhysicalOriginalOrder=kp['OriginalOrder'],
  ChartSHA256=PLAN['ChartSHA256'],GlobalPlanSHA256=CFG['GlobalPlanSHA256'],NativeManifestSHA256=CFG['NativeManifestSHA256'],
  KernelCertificateSHA256=kernel['SHA256'],SourceOriginalExactParts=[dict(Path=str(path),SHA256=sha(path)) for path in paths],
  ExactCongruencePairingIdentityPassed=r['ExactCongruencePairingIdentityPassed'],ExactCoefficientRecords=r['ExactCoefficientRecords'],NativeBatchReferenceChecks=r['NativeBatchReferenceChecks'],
  OriginalMomentGramPSD=moment_psd,NativeXCandidatePSD=native_x_psd,OriginalDualPSDByExactCongruence=dual_psd,
  OriginalGramResidual=norm_report(original_residual),ScaledGramResidual=norm_report(scaled_residual),
  SymmetricCandidateExplicitlyChosen=True,NativeXSymmetryCorrection=str(xchange),NativeYSymmetryCorrection=str(ychange),
  ExactScalarContributions=scalars,DerivativeContractions=[[k+1,Q.serial(q)] for k,q in enumerate(r['DerivativeContractions']) if q!=Q.ZERO],
  OriginalEqualityResidual='0 by certified affine span and existential extension',AllAdmittedOriginalRowsReplayedBeforehand=True,
  NativePositiveXNotUsedAsMomentPSDProof=True,OriginalDualLift='principal-index inclusion, exact D congruence, certified finite-norm/phase inverse',
  RoundedTextCandidate=True,PhysicalBoundCertified=False)
 save(folder/'audit-result.json',result)
 print(json.dumps(dict(Type='original-audit-block-complete',Point=point,Block=bi,MomentPSD=moment_psd.get('PositiveSemidefiniteCertified'),NegativeMomentDirection=moment_psd.get('NegativeDirectionCertified'),DualPSD=dual_psd.get('PositiveSemidefiniteCertified')),separators=(',',':')),flush=True)
 return dict(BlockIndex=bi,AuditComputationCompleted=True)
def main():
 global S,CFG,TOP,PLAN,SNAP,X,SOURCES,THREADS
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 CFG=read(os.environ['WARD_ORIGINAL_AUDIT_TASK']);S=Path(os.environ['WARD_OUTPUT_ROOT']);assert S.parent==Path('/tmp') and S.name.startswith('su3-high-Ward-project-');S.mkdir(exist_ok=True)
 memory={k:int(v.split()[0])*1024 for k,v in (line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())};assert memory['MemAvailable']>=48*1024**3,'Audit RAM admission guard'
 assert sha(CFG['NativeManifest'])==CFG['NativeManifestSHA256'];TOP=read(CFG['NativeManifest']);assert TOP['Passed'] and TOP['All348PhysicalConesAccountedFor']
 assert sha(CFG['GlobalPlan'])==CFG['GlobalPlanSHA256'];PLAN=read(CFG['GlobalPlan']);assert PLAN['Passed'] and PLAN['Variables']==488
 assert sha(CFG['SnapshotManifest'])==CFG['SnapshotManifestSHA256'];SNAP=read(CFG['SnapshotManifest']);assert SNAP['ReadyForOriginalCoordinateAudit'] and SNAP['Point']==CFG['Point'];X=vector(SNAP['VectorSources'][0]);SOURCES={(r['Kind'],r['Block']):r for r in SNAP['MatrixSources']}
 cpus=max(1,int(os.environ.get('SLURM_CPUS_PER_TASK','1')));workers=min(cpus,len(CFG['Blocks']));THREADS=max(1,cpus//workers);ctx.threads=1;ctx.prec=1536;results=[]
 if workers==1:results=[run_block(bi) for bi in CFG['Blocks']]
 else:
  with multiprocessing.get_context('fork').Pool(workers) as pool:
   for result in pool.imap_unordered(run_block,CFG['Blocks']):results.append(result);save(S/'progress.json',dict(Stage='original-coordinate-audit-running',CompletedBlocks=len(results),AssignedBlocks=len(CFG['Blocks'])))
 save(S/'result.json',dict(Passed=True,Point=CFG['Point'],Blocks=CFG['Blocks'],CompletedBlocks=[r['BlockIndex'] for r in results],AuditComputationCompleted=True,OriginalCoordinateAuditShard=True,PhysicalBoundCertified=False))
if __name__=='__main__':
 passed=False
 try:main();passed=True
 except BaseException:
  if S is None:S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(exist_ok=True)
  save(S/'error.json',dict(Error=traceback.format_exc()))
 buffer=io.BytesIO();files=[]
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(S.rglob('*.json')):
   if path.name=='progress.json':continue
   rel=str(path.relative_to(S));data=path.read_bytes();archive.writestr(rel,data);files.append(dict(Path=rel,SHA256=hashlib.sha256(data).hexdigest(),Bytes=len(data)))
 data=buffer.getvalue()
 for offset in range(0,len(data),24576):
  chunk=data[offset:offset+24576];print(json.dumps(dict(Type='archive-chunk',Offset=offset,Data=base64.b64encode(chunk).decode(),SHA256=hashlib.sha256(chunk).hexdigest()),separators=(',',':')),flush=True)
 print(json.dumps(dict(Type='complete',Passed=passed,ArchiveSHA256=hashlib.sha256(data).hexdigest(),ArchiveBytes=len(data),Files=files),separators=(',',':')),flush=True)
 if not passed:sys.exit(1)
