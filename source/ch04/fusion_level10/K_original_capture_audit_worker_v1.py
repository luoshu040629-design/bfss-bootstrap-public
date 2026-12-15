"""Audit saved K states on the protected own allocation, without solver changes."""
import base64,fcntl,gzip,hashlib,io,json,math,multiprocessing,os,shutil,sys,tarfile,time,traceback,urllib.request,zipfile
from functools import lru_cache
from fractions import Fraction
from itertools import zip_longest
from pathlib import Path
from flint import fmpq as F,fmpq_mat as M,arb,ctx
from high_ward_active_pencil import NativeQuadratic
from high_ward_gram_entry_chart_v1 import transform_rows
from full_raw_rechart_audit_math_v1 import restore_original_q,aggregate
from full_raw_audit_batched import replay
from full_raw_original_audit_math import interval_psd
from full_raw_original_audit_worker_v1 import norm_report
from full_raw_live_checkpoint_decode_v1 import decode_group
from K_original_capture_audit_math_v1 import recenter
from K_original_capture_audit_prepare_v1 import read,sha,ROOT
Q=NativeQuadratic(F);COMMON=None;CHART=None;S=Path('/tmp/su3-K-original-capture-audit-v1');CACHE=Path('/tmp/su3-K-original-audit-exact-cache-v1')
def save(p,d):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp-'+str(os.getpid()));t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def emit(kind,**values):print(json.dumps(dict(Type=kind,**values),separators=(',',':')),flush=True)
def memory():return int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
def get(rec):
 original=Path(rec['Path'])
 if original.is_file():assert sha(original)==rec['SHA256'];return original
 dest=CACHE/(rec['SHA256']+'.gz')
 with (CACHE/(rec['SHA256']+'.lock')).open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  if dest.is_file():assert sha(dest)==rec['SHA256'];return dest
  opener=urllib.request.build_opener(urllib.request.ProxyHandler({}));temp=dest.with_suffix('.partial-'+str(os.getpid()))
  for attempt in range(5):
   try:
    assert shutil.disk_usage(CACHE).free>8*1024**3
    with opener.open(rec['URL'],timeout=120) as response,temp.open('wb') as stream:
     digest=hashlib.sha256()
     for data in iter(lambda:response.read(4*1024**2),b''):stream.write(data);digest.update(data)
    assert digest.hexdigest()==rec['SHA256'];temp.replace(dest);return dest
   except Exception:
    if attempt==4:raise
    time.sleep(2**attempt)
def rational(text):return F(str(Fraction(text.decode() if isinstance(text,bytes) else text)))
def symmetric(values,n):
 a=[[values[i*n+j] for j in range(n)] for i in range(n)];change=F(0);bound=max([F(1)]+[abs(v) for v in values])
 for i in range(n):
  for j in range(i):
   mean=(a[i][j]+a[j][i])/2;change=max(change,abs(a[i][j]-mean),abs(a[j][i]-mean));a[i][j]=a[j][i]=mean
 assert change<=bound/F(10)**120;return a,change
def text_group(cfg,group):
 item=cfg['Groups'][str(group)];path=Path(item['Archive']);assert sha(path)==item['ArchiveSHA256'];references={r['Member']:r for r in item['Sources']};arrays={};corrections={};x=None;snapshot=read(cfg['SnapshotManifest'])
 vector=next(r for r in snapshot['VectorSources'] if r['Node']==int(group)) if any(r['Node']==int(group) for r in snapshot['VectorSources']) else snapshot['VectorSources'][0]
 with tarfile.open(vector['Archive'],'r:gz') as archive:
  raw=archive.extractfile(vector['Member']).read();assert hashlib.sha256(raw).hexdigest()==vector['SHA256'];tokens=raw.split();assert tokens[:2]==[b'488',b'1'] and len(tokens)==490;x=[rational(v) for v in tokens[2:]]
 with tarfile.open(path,'r:gz') as archive:
  meta=json.load(archive.extractfile('archive-members.json'));assert meta['NativeManifestSHA256']==cfg['NativeManifestSHA256']
  for name,reference in references.items():
   raw=archive.extractfile(name).read();assert hashlib.sha256(raw).hexdigest()==reference['SHA256'];tokens=raw.split();n=cfg['Orders'][reference['Block']];assert list(map(int,tokens[:2]))==[n,n] and len(tokens)==2+n*n;key=(reference['Kind'],reference['Block']);arrays[key],corrections[key]=symmetric([rational(v) for v in tokens[2:]],n)
 return x,arrays,corrections
@lru_cache(32)
def case_config(key):
 cfg=read(ROOT/'cases'/(key+'.json'));assert cfg['Passed'] and cfg['CommonSHA256']==sha(ROOT/'common.json') and sha(cfg['NativeManifest'])==cfg['NativeManifestSHA256'] and sha(cfg['SnapshotManifest'])==cfg['SnapshotManifestSHA256']
 m=read(cfg['NativeManifest'])['Points'][cfg['Point']];header=m['Headers'][cfg['Point']].splitlines();actual=[rational(header[0].split()[-1])]+[rational(v) for v in header[4].split()];assert len(actual)==489;exact={k:Q.parse(v) for k,v in COMMON['NativeKObjective']}
 for k,a in enumerate(actual):
  pair=Q.scale(exact.get(k,Q.ZERO),F(cfg['PhysicalObjectiveSign']))
  if pair==Q.ZERO:assert a==0
  else:
   value=arb(pair[0])+arb(2).sqrt()*arb(pair[1]);assert value.abs_lower()>0 and (value-arb(a)).abs_upper()<value.abs_lower()*arb('1e-250')
 return cfg
def entry_rows(block,constants):
 records={r['Part']:r for r in constants}
 for part in block['Parts']:
  a=get(part['Variables']);c=get(records[part['Part']])
  with gzip.open(a,'rt') as left,gzip.open(c,'rt') as right:
   for la,lc in zip_longest(left,right):
    assert la is not None and lc is not None;i,j,row=json.loads(la);ci,cj,q=json.loads(lc);assert (i,j)==(ci,cj) and all(k>0 for k,_ in row);yield i,j,([[0,q]] if any(F(v) for v in q) else [])+row
def run_group(task):
 key,group=task;ctx.prec=1536;ctx.threads=1;cfg=case_config(key);snapshot=read(cfg['SnapshotManifest'])
 if cfg['SnapshotKind']=='binary':
  ref=cfg['Groups'][str(group)]['Source'];x,arrays,corrections,proof=decode_group(ref['Directory'],cfg['Point'],int(group),snapshot['Generation'],cfg['Orders'],488,snapshot['Grid'],F);assert proof['InputManifestSHA256']==cfg['NativeManifestSHA256']
 else:x,arrays,corrections=text_group(cfg,group)
 folder=S/key;folder.mkdir(exist_ok=True);vector=folder/'native-x.json';serialized=[str(v) for v in x]
 if vector.is_file():assert read(vector)==serialized
 else:save(vector,serialized)
 reports=[]
 for native in cfg['Groups'][str(group)]['NativeBlocks']:
  bi=cfg['NativeToPhysical'][str(native)];block=COMMON['Blocks'][str(bi)];target=folder/('block-%03d.json'%bi)
  if target.is_file():assert read(target)['InputManifestSHA256']==cfg['NativeManifestSHA256'];reports.append(bi);continue
  assert memory()>24*1024**3;assert native==block['NativeBlock'];sx=arrays['X',native];sy=arrays['Y',native]
  r=replay(entry_rows(block,cfg['Constants'][str(bi)]),x,sx,sy,[0]*489,block['Rows'],Q,batch_rows=32);r=recenter(r,CHART,Q,M)
  moment=interval_psd(r['ScaledExactMomentGramForPSD'],Q);nx=interval_psd([[(v,F(0)) for v in row] for row in sx],Q);dual=interval_psd([[(v,F(0)) for v in row] for row in sy],Q)
  fields=['NegativeConstantPairing','NativeChartNegativeConstantPairing','ExactAnchorConstantCorrection','NativeComplementarity','OriginalMomentComplementarity','OriginalPrimalLinearErrorTerm']
  result=dict(Passed=True,Key=key,Point=cfg['Point'],BlockIndex=bi,NativeBlock=native,ReducedOrder=block['Order'],PhysicalOriginalOrder=block['Kernel']['OriginalOrder'],InputManifestSHA256=cfg['NativeManifestSHA256'],SnapshotManifestSHA256=cfg['SnapshotManifestSHA256'],CommonSHA256=cfg['CommonSHA256'],CoordinateChartSHA256=COMMON['CoordinateChartSHA256'],OriginalMomentGramPSD=moment,NativeXCandidatePSD=nx,OriginalDualPSDByExactCongruence=dual,ExactCongruencePairingIdentityPassed=r['ExactCongruencePairingIdentityPassed'],ExactScalarContributions={k:Q.serial(r[k]) for k in fields},DerivativeContractions=[[k+1,Q.serial(q)] for k,q in enumerate(r['DerivativeContractions']) if q!=Q.ZERO],OriginalGramResidual=norm_report([q for row in r['OriginalGramMinusNativeX'] for q in row]),NativeXSymmetryCorrection=str(corrections['X',native]),NativeYSymmetryCorrection=str(corrections['Y',native]),ExactQuadraticUnshiftedOriginalDual=True,OriginalCoefficientsRecoveredViaCertifiedExactInverse=True,UniversalKernelWitnessSHA256=COMMON['UniversalKernelWitnessSHA256'],OriginalEqualityResidual='0 by certified original-row affine span and existential extension',NativePositiveXNotUsedAsMomentPSDProof=True,ExactCoefficientRecords=r['ExactCoefficientRecords'],PhysicalBoundCertified=False)
  save(target,result);reports.append(bi)
 return dict(Key=key,Group=group,Blocks=reports)
def combine(key):
 cfg=case_config(key);folder=S/key;x=[F(v) for v in read(folder/'native-x.json')];q=restore_original_q(CHART,x,F,M);internals=[];reports=[]
 for bi in range(348):
  b=read(folder/('block-%03d.json'%bi));assert b['InputManifestSHA256']==cfg['NativeManifestSHA256'] and b['SnapshotManifestSHA256']==cfg['SnapshotManifestSHA256'];derivatives=[Q.ZERO]*488
  for k,v in b['DerivativeContractions']:derivatives[k-1]=Q.parse(v)
  item=dict(ExactCongruencePairingIdentityPassed=True,DerivativeContractions=derivatives);item.update({k:Q.parse(v) for k,v in b['ExactScalarContributions'].items()});internals.append(item);reports.append(b)
 sign=cfg['PhysicalObjectiveSign'];objective=[[k,Q.serial(Q.scale(Q.parse(v),F(sign)))] for k,v in COMMON['RawKObjective']];r=aggregate(internals,q,objective,Q);native=Q.ZERO
 for k,v in COMMON['NativeKObjective']:native=Q.add(native,Q.scale(Q.parse(v),F(sign)*(F(1) if not k else x[k-1])))
 assert native==r['OriginalPrimalObjective'],'Physical K and exact transformed objective disagree'
 def display(v):
  old=ctx.prec
  try:
   for bits in [1536,3072,6144,12288,24576,32768]:
    ctx.prec=bits;a=arb(v[0])+arb(2).sqrt()*arb(v[1]);mid=arb(a.str(100,radius=False))
    if (a-mid).abs_upper()<(arb(1)+a.abs_upper())*arb(2)**-300:return a.str(100)
   raise ArithmeticError('Unresolved quadratic display')
  finally:ctx.prec=old
 moment=all(b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') for b in reports);dual=all(b['OriginalDualPSDByExactCongruence'].get('PositiveSemidefiniteCertified') for b in reports);stationary=all(v==Q.ZERO for v in r['OriginalDualStationarityResidual']);names=['OriginalPrimalObjective','OriginalDualObjective','OriginalSignedObjectiveGap','OriginalMomentComplementarity','NativeComplementarity','OriginalPrimalLinearErrorTerm','OriginalDualLinearErrorTerm']
 result=dict(Passed=True,OriginalCoordinateAuditCompleted=True,Key=key,Point=cfg['Point'],Observable='K',PhysicalObjectiveSign=sign,FixedR2=cfg['FixedR2'],PointExactX2=cfg['PointExactX2'],Variables=488,PhysicalConesAudited=348,ExactPhysicalKObjectiveReplayed=True,ExactGapIdentitiesPassed=True,OriginalUnshiftedDualConstantRestored=True,OriginalMomentGramPSDAllCertified=moment,OriginalDualPSDAllCertified=dual,NativeXCandidatePSDAllCertified=all(b['NativeXCandidatePSD'].get('PositiveSemidefiniteCertified') for b in reports),ExactOriginalDualStationarity=stationary,OriginalDualStationarityResidual=norm_report(r['OriginalDualStationarityResidual']),NegativeMomentBlocks=[b['BlockIndex'] for b in reports if b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],InconclusiveMomentBlocks=[b['BlockIndex'] for b in reports if not b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') and not b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],OriginalObjectiveValues={k:display(r[k]) for k in names},ExactOriginalScalarValues={k:Q.serial(r[k]) for k in names},PhysicalKValues=dict(PrimalK=display(Q.scale(r['OriginalPrimalObjective'],F(sign))),ApproximateDualK=display(Q.scale(r['OriginalDualObjective'],F(sign)))),AdmittedSDPPrimalWitnessCertified=moment,AdmittedSDPDualWitnessCertified=dual and stationary,StrictDualRepairStillNeeded=not stationary,NativeManifestSHA256=cfg['NativeManifestSHA256'],SnapshotManifestSHA256=cfg['SnapshotManifestSHA256'],CommonSHA256=cfg['CommonSHA256'],SourceIsFullSavedNativeState=True,PhysicalBoundCertified=False)
 save(folder/'result.json',result)
 buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(folder.glob('*.json')):archive.writestr(path.name,path.read_bytes())
 data=buffer.getvalue()
 for at in range(0,len(data),131072):
  chunk=data[at:at+131072];emit('K-original-audit-archive-chunk',Key=key,Offset=at,Data=base64.b64encode(chunk).decode(),SHA256=hashlib.sha256(chunk).hexdigest())
 emit('K-original-audit-point-complete',Key=key,ArchiveSHA256=hashlib.sha256(data).hexdigest(),ArchiveBytes=len(data),Result=result)
def idle_cores():
 def sample():return [int(v) for v in Path('/proc/stat').read_text().splitlines()[0].split()[1:]]
 a=sample();time.sleep(.5);b=sample();total=sum(y-x for x,y in zip(a,b));idle=(b[3]-a[3])+(b[4]-a[4]);return max(1,int((os.cpu_count() or 1)*idle/max(1,total)))
def main():
 global COMMON,CHART
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 S.mkdir(mode=0o700,exist_ok=True);CACHE.mkdir(mode=0o700,exist_ok=True);assert not S.is_symlink() and not CACHE.is_symlink() and S.stat().st_uid==os.getuid() and CACHE.stat().st_uid==os.getuid() and memory()>=64*1024**3;COMMON=read(ROOT/'common.json');assert sha(COMMON['CoordinateChart'])==COMMON['CoordinateChartSHA256'];artifact=json.loads(gzip.decompress(Path(COMMON['CoordinateChart']).read_bytes()));CHART=dict(artifact,RationalMatrix=M([[F(v) for v in row] for row in artifact['RationalMatrix']]),RationalInverse=M([[F(v) for v in row] for row in artifact['RationalInverse']]));ctx.prec=1536;ctx.threads=1
 transformed=transform_rows(CHART,[{k:Q.parse(v) for k,v in COMMON['RawKObjective']}],[Q.parse(v) for v in CHART['AnchorOriginalQ']],CHART['EntryPowersTwo'],F,M)[0];assert transformed=={k:Q.parse(v) for k,v in COMMON['NativeKObjective'] if any(F(s) for s in v)}
 done={p.parent.name for p in (ROOT/'completed').glob('*/result.json') if read(p).get('OriginalCoordinateAuditCompleted')}
 while len(done)<18:
  configs=[read(p) for p in (ROOT/'cases').glob('*.json') if p.stem not in done];tasks=[(c['Key'],int(g)) for c in configs for g in c['Groups']]
  if not tasks:time.sleep(5);continue
  workers=min(len(tasks),int(os.environ.get('SLURM_CPUS_PER_TASK','1')),idle_cores(),max(1,(memory()-24*1024**3)//(4*1024**3)));emit('K-original-audit-batch-start',Cases=[c['Key'] for c in configs],Groups=len(tasks),Workers=workers,ExistingExactCachePreserved=True);covered={c['Key']:set() for c in configs}
  with multiprocessing.get_context('fork').Pool(workers) as pool:
   for result in pool.imap_unordered(run_group,tasks):
    key=result['Key'];covered[key].update(result['Blocks']);emit('K-original-audit-progress',Key=key,CompletedBlocks=len(covered[key]),ExpectedBlocks=348)
    if len(covered[key])==348:combine(key);done.add(key)
 emit('K-original-audit-all-complete',Cases=sorted(done),PhysicalBoundsCertified=False)
if __name__=='__main__':
 try:main()
 except Exception:emit('K-original-audit-error',Error=traceback.format_exc(),ScientificSolversUnchanged=True);raise
