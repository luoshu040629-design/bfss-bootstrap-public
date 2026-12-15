"""Audit actual R4 objectives from complete binary captures in both coordinate charts."""
import base64,gzip,hashlib,io,json,multiprocessing,os,time,traceback,zipfile,urllib.request
from pathlib import Path
from flint import fmpq as F,fmpq_mat as M,arb,ctx
import K_original_capture_audit_worker_v1 as W
from R4_saved_original_audit_prepare_v1 import ROOT,KEYS,read,sha
from full_raw_audit_batched import replay
from full_raw_rechart_audit_math_v1 import aggregate,restore_original_q
from full_raw_live_checkpoint_decode_v1 import decode_group
from K_original_capture_audit_math_v1 import recenter
from full_raw_original_audit_math import interval_psd
Q=W.Q;S=Path('/tmp/su3-R4-saved-original-audit-20261215-v1')
def bound(q):return abs(q[0])+2*abs(q[1])
def emit(kind,**values):print(json.dumps(dict(Type=kind,**values),separators=(',',':')),flush=True)
def cfg(key):
 c=read(ROOT/'cases'/(key+'.json'));assert c['Passed'] and c['CommonSHA256']==sha(ROOT/'common.json') and sha(c['NativeManifest'])==c['NativeManifestSHA256'] and sha(c['SnapshotManifest'])==c['SnapshotManifestSHA256'];return c
def raw_entries(m,plan,point,bi):
 block=plan['Points'][point]['Blocks'][bi]
 for rec in sorted(m['OriginalExactPencils'][str(bi)],key=lambda r:r['Part']):
  assert rec['SHA256']==block['ExactParts'][rec['Part']]['SHA256'];opener=urllib.request.build_opener(urllib.request.ProxyHandler({}));digest=hashlib.sha256();size=[0]
  class HashingReader:
   def __init__(self,source):self.source=source
   def read(self,n=-1):
    raw=self.source.read(n);digest.update(raw);size[0]+=len(raw);return raw
  with opener.open(rec['URL'],timeout=120) as response:
   with gzip.GzipFile(fileobj=HashingReader(response)) as zipped:
    with io.TextIOWrapper(zipped) as stream:
     for line in stream:yield json.loads(line)
  assert digest.hexdigest()==rec['SHA256'],'Streaming raw R4 pencil differs from its certified exact part'
  if rec.get('Bytes') is not None:assert size[0]==rec['Bytes']
def run_group(task):
 key,group=task;ctx.prec=1536;ctx.threads=1;c=cfg(key);snap=read(c['SnapshotManifest']);m=read(c['NativeManifest'])['Points'][c['Point']]
 if c['SnapshotKind']=='binary':x,arrays,corrections,proof=decode_group(c['Groups'][str(group)]['Source']['Directory'],c['Point'],group,snap['Generation'],c['Orders'],488,snap['Grid'],F);assert proof['InputManifestSHA256']==c['NativeManifestSHA256']
 else:x,arrays,corrections=W.text_group(c,group)
 folder=S/key;folder.mkdir(exist_ok=True);vector=folder/'native-x.json';serialized=[str(v) for v in x]
 if vector.is_file():assert read(vector)==serialized
 else:W.save(vector,serialized)
 plan=read(c['RawScalingPlan']) if not c['GramEntryCoordinates'] else None;reports=[]
 for native in c['Groups'][str(group)]['NativeBlocks']:
  bi=c['NativeToPhysical'][str(native)];block=W.COMMON['Blocks'][str(bi)];target=folder/('block-%03d.json'%bi)
  if target.is_file():assert read(target)['InputManifestSHA256']==c['NativeManifestSHA256'];reports.append(bi);continue
  assert W.memory()>24*1024**3;rows=c['RowsByPhysicalBlock'][str(bi)];sx=arrays['X',native];sy=arrays['Y',native];totals=[F(0),F(0)];source=W.entry_rows(block,c['Constants'][str(bi)]) if c['GramEntryCoordinates'] else raw_entries(m,plan,c['Point'],bi)
  def entries():
   for i,j,terms in source:
    constant=next((Q.parse(q) for k,q in terms if k==0),Q.ZERO);weight=1 if i==j else 2;a=bound(constant)*F(2)**(rows[i]+rows[j])*weight;totals[0]+=a*abs(sy[i][j]);totals[1]+=a;yield i,j,terms
  powers=[0]*489 if c['GramEntryCoordinates'] else plan['Points'][c['Point']]['VariablePowersTwo'];r=replay(entries(),x,sx,sy,powers,rows,Q,batch_rows=32)
  if c['GramEntryCoordinates']:r=recenter(r,W.CHART,Q,M)
  else:r.update(NativeChartNegativeConstantPairing=r['NegativeConstantPairing'],ExactAnchorConstantCorrection=Q.ZERO,OriginalUnshiftedDualConstantRestored=True)
  moment=interval_psd(r['ScaledExactMomentGramForPSD'],Q);nx=interval_psd([[(v,F(0)) for v in row] for row in sx],Q);dual=interval_psd([[(v,F(0)) for v in row] for row in sy],Q);fields=['NegativeConstantPairing','NativeChartNegativeConstantPairing','ExactAnchorConstantCorrection','NativeComplementarity','OriginalMomentComplementarity','OriginalPrimalLinearErrorTerm'];result=dict(Passed=True,Observable='R4',Key=key,Point=c['Point'],BlockIndex=bi,NativeBlock=native,InputManifestSHA256=c['NativeManifestSHA256'],SnapshotManifestSHA256=c['SnapshotManifestSHA256'],OriginalMomentGramPSD=moment,NativeXCandidatePSD=nx,OriginalDualPSDByExactCongruence=dual,ExactCongruencePairingIdentityPassed=r['ExactCongruencePairingIdentityPassed'],ExactScalarContributions={k:Q.serial(r[k]) for k in fields},DerivativeContractions=[[k+1,Q.serial(q)] for k,q in enumerate(r['DerivativeContractions']) if q!=Q.ZERO],NativeConstantAbsoluteContractionBound=str(totals[0]),NativeDualAsymmetryEnvelope=str(totals[1]*corrections['Y',native]),OriginalGramResidual=W.norm_report([q for row in r['OriginalGramMinusNativeX'] for q in row]),NoKObjectiveCertificationReused=True,PhysicalBoundCertified=False);W.save(target,result);reports.append(bi)
 return dict(Key=key,Group=group,Blocks=reports)
def display(q):
 old=ctx.prec
 try:
  for bits in [1536,3072,6144,12288,24576,32768]:
   ctx.prec=bits;a=arb(q[0])+arb(2).sqrt()*arb(q[1]);mid=arb(a.str(100,radius=False))
   if (a-mid).abs_upper()<(arb(1)+a.abs_upper())*arb(2)**-300:return a.str(100)
  raise ArithmeticError('Unresolved R4 objective evaluation')
 finally:ctx.prec=old
def combine(key):
 c=cfg(key);folder=S/key;x=[F(v) for v in read(folder/'native-x.json')];m=read(c['NativeManifest'])['Points'][c['Point']]
 if c['GramEntryCoordinates']:q=restore_original_q(W.CHART,x,F,M)
 else:powers=read(c['RawScalingPlan'])['Points'][c['Point']]['VariablePowersTwo'];q=[(v*F(2)**powers[k+1],F(0)) for k,v in enumerate(x)]
 internals=[];reports=[];nativeconstant=Q.ZERO;dabs=F(0);symmetry=F(0)
 for bi in range(348):
  b=read(folder/('block-%03d.json'%bi));assert b['InputManifestSHA256']==c['NativeManifestSHA256'] and b['SnapshotManifestSHA256']==c['SnapshotManifestSHA256'];derivatives=[Q.ZERO]*488
  for k,v in b['DerivativeContractions']:derivatives[k-1]=Q.parse(v)
  item=dict(ExactCongruencePairingIdentityPassed=True,DerivativeContractions=derivatives);item.update({k:Q.parse(v) for k,v in b['ExactScalarContributions'].items()});internals.append(item);reports.append(b);nativeconstant=Q.add(nativeconstant,Q.parse(b['ExactScalarContributions']['NativeChartNegativeConstantPairing']));dabs+=F(b['NativeConstantAbsoluteContractionBound']);symmetry+=F(b['NativeDualAsymmetryEnvelope'])
 r=aggregate(internals,q,c['SignedRawR4Objective'],Q);compiled={k:Q.parse(v) for k,v in c['SignedNativeR4Objective']};native=Q.ZERO;pabs=F(0)
 for k,a in compiled.items():factor=F(1) if not k else x[k-1];native=Q.add(native,Q.scale(a,factor));pabs+=bound(a)*abs(factor)
 assert native==r['OriginalPrimalObjective'],'Signed physical R4 and native objective disagree';header=m['Headers'][c['Point']].splitlines();numeric=[line for line in header if line.strip() and not line.startswith('*')];actual=[F(str(__import__('fractions').Fraction(next((line.split()[-1] for line in header if 'sdpb.objectiveConst' in line),'0'))))]+[F(str(__import__('fractions').Fraction(t))) for t in numeric[3].split()];assert len(actual)==489;ctx.prec=3072
 for k,v in enumerate(actual):
  a=compiled.get(k,Q.ZERO);expected=arb(a[0])+arb(2).sqrt()*arb(a[1])
  if a==Q.ZERO:assert v==0
  else:assert expected.abs_lower()>0 and (expected-arb(v)).abs_upper()<expected.abs_lower()*arb('1e-250')
 nd=Q.add(compiled.get(0,Q.ZERO),nativeconstant);pv=arb(native[0])+arb(2).sqrt()*arb(native[1]);dv=arb(nd[0])+arb(2).sqrt()*arb(nd[1]);error=arb(F(2)**-450)*(1+arb(pabs+dabs+bound(compiled.get(0,Q.ZERO))))+arb(symmetry);den=(pv+dv).abs_lower()-2*error;den=den if den>1 else arb(1);upper=((pv-dv).abs_upper()+2*error)/den;qualified=bool(upper<=arb(F(1,10**7)));moment=all(b['OriginalMomentGramPSD']['PositiveSemidefiniteCertified'] for b in reports);dual=all(b['OriginalDualPSDByExactCongruence']['PositiveSemidefiniteCertified'] for b in reports);sign=F(c['PhysicalObjectiveSign']);stationary=all(v==Q.ZERO for v in r['OriginalDualStationarityResidual']);names=['OriginalPrimalObjective','OriginalDualObjective','OriginalSignedObjectiveGap','OriginalMomentComplementarity','NativeComplementarity','OriginalPrimalLinearErrorTerm','OriginalDualLinearErrorTerm'];result=dict(Passed=True,OriginalCoordinateAuditCompleted=True,Key=key,Point=c['Point'],PointExactX2=c['PointExactX2'],FixedR2=c['FixedR2'],Observable='R4',PhysicalObjectiveSign=int(sign),Variables=488,PhysicalConesAudited=348,ExactPhysicalR4ObjectiveReplayed=True,ExactGapIdentitiesPassed=True,OriginalUnshiftedDualConstantRestored=True,NoKObjectiveCertificationReused=True,OriginalMomentGramPSDAllCertified=moment,OriginalDualPSDAllCertified=dual,NativeXCandidatePSDAllCertified=all(b['NativeXCandidatePSD']['PositiveSemidefiniteCertified'] for b in reports),NegativeMomentBlocks=[b['BlockIndex'] for b in reports if b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],ExactOriginalDualStationarity=stationary,OriginalDualStationarityResidual=W.norm_report(r['OriginalDualStationarityResidual']),OriginalObjectiveValues={k:display(r[k]) for k in names},PhysicalR4Values=dict(PrimalR4=display(Q.scale(r['OriginalPrimalObjective'],sign)),ApproximateDualR4=display(Q.scale(r['OriginalDualObjective'],sign))),NativeGapQualified=qualified,NativeNormalizedGapUpper=upper.abs_upper().str(100,radius=False),NativeGapInterval=upper.str(100),ObjectiveRoundoffAndSymmetryEnvelope=error.str(100),NativeGapRecomputedFromThisFullSavedGeneration=True,AdmittedSDPPrimalWitnessCertified=moment,AdmittedSDPDualWitnessCertified=dual and stationary,NativeManifestSHA256=c['NativeManifestSHA256'],SnapshotManifestSHA256=c['SnapshotManifestSHA256'],ExactR4ObjectiveSHA256=c['ExactR4ObjectiveSHA256'],OriginalEqualityResidual='0 by certified original-row affine span and existential extension',PhysicalBoundCertified=False);W.save(folder/'result.json',result);buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(folder.glob('*.json')):archive.writestr(path.name,path.read_bytes())
 data=buffer.getvalue()
 for at in range(0,len(data),131072):part=data[at:at+131072];emit('R4-saved-audit-archive-chunk',Key=key,Offset=at,Data=base64.b64encode(part).decode(),SHA256=hashlib.sha256(part).hexdigest())
 emit('R4-saved-audit-point-complete',Key=key,ArchiveSHA256=hashlib.sha256(data).hexdigest(),ArchiveBytes=len(data),Result=result)
def main():
 if hasattr(__import__('sys'),'set_int_max_str_digits'):__import__('sys').set_int_max_str_digits(0)
 S.mkdir(mode=0o700,exist_ok=True);W.CACHE.mkdir(mode=0o700,exist_ok=True);assert W.memory()>64*1024**3;W.COMMON=read(ROOT/'common.json');artifact=json.loads(gzip.decompress(Path(W.COMMON['CoordinateChart']).read_bytes()));W.CHART=dict(artifact,RationalMatrix=M([[F(v) for v in row] for row in artifact['RationalMatrix']]),RationalInverse=M([[F(v) for v in row] for row in artifact['RationalInverse']]));ctx.prec=1536;ctx.threads=1;done={p.parent.name for p in (ROOT/'completed').glob('*/result.json')}
 while len(done)<len(KEYS):
  configs=[cfg(p.stem) for p in (ROOT/'cases').glob('*.json') if p.stem not in done];tasks=[(c['Key'],int(g)) for c in configs for g in c['Groups']]
  if not tasks:time.sleep(3);continue
  workers=min(len(tasks),int(os.environ.get('SLURM_CPUS_PER_TASK','1')),W.idle_cores(),max(1,(W.memory()-24*1024**3)//(4*1024**3)));emit('R4-saved-audit-batch-start',Cases=[c['Key'] for c in configs],Groups=len(tasks),Workers=workers);covered={c['Key']:set() for c in configs}
  with multiprocessing.get_context('fork').Pool(workers) as pool:
   for result in pool.imap_unordered(run_group,tasks):
    key=result['Key'];covered[key].update(result['Blocks']);emit('R4-saved-audit-progress',Key=key,CompletedBlocks=len(covered[key]),ExpectedBlocks=348)
    if len(covered[key])==348:combine(key);done.add(key)
 emit('R4-saved-audit-all-complete',Cases=sorted(done))
if __name__=='__main__':
 try:main()
 except Exception:emit('R4-saved-audit-error',Error=traceback.format_exc(),NoScientificSolversChanged=True);raise
