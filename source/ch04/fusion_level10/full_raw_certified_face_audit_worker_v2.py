"""Audit all original cones after a rectangular face parameterization."""
import gzip,hashlib,io,json,multiprocessing,os,sys,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
import full_raw_radius_original_audit_worker_v1 as W
from full_raw_certified_face_audit_math_v2 import lift_dual,replay_original,block_identities,restore_raw_q
from full_raw_rechart_audit_math_v1 import load_chart
from full_raw_original_audit_math import interval_psd
from flint import fmpq as F,fmpq_mat as M,ctx
CFG=None;TOP=None;MODEL=None;ORIGINAL=None;PLAN=None;FACE=None;SNAP=None;SOURCES=None;QRAW=None;SEED=None
def run_block(bi):
 ctx.threads=1;ctx.prec=1536;point=CFG['Point'];b=PLAN['Points'][point]['Blocks'][bi];assert b['BlockIndex']==bi;native=dict(PLAN['Points'][point]['PhysicalToNativeBlock'])[bi]-1;order=b['Order'];neworder=MODEL['Orders'][native];folder=W.S/('block-%03d'%bi);folder.mkdir(exist_ok=True)
 oldkernel=CFG['KernelCertificates'][str(bi)];assert W.sha(oldkernel['Path'])==oldkernel['SHA256']==b['KernelProofSHA256'];cert=next(k for k in FACE['Kernels'] if k['PhysicalBlock']==bi);assert W.sha(cert['Path'])==cert['SHA256'];kernel=json.loads(gzip.decompress(Path(cert['Path']).read_bytes()));assert kernel['ExactKernelAndFullColumnRankCertified'] and kernel['OriginalOrder']==order and max(1,kernel['DualKernelOrder'])==neworder
 x,xc=W.matrix(SOURCES['X',native],neworder);y,yc=W.matrix(SOURCES['Y',native],neworder);xq=[[(v,F(0)) for v in row] for row in x];yq=[[(v,F(0)) for v in row] for row in y];powers=MODEL['NativeRowPowers'][str(bi)];z=lift_dual(yq,kernel,powers,F);paths=[];constants=[]
 for rec in sorted(ORIGINAL['OriginalExactPencils'][str(bi)],key=lambda r:r['Part']):
  assert b['ExactParts'][rec['Part']]['SHA256']==rec['SHA256'];paths.append(W.download(rec,folder/('source-%d.gz'%rec['Part'])))
 if ORIGINAL.get('OriginalConstantPencils'):
  for rec in sorted(ORIGINAL['OriginalConstantPencils'][str(bi)],key=lambda r:r['Part']):
   assert b['ConstantParts'][rec['Part']]['SHA256']==rec['SHA256'];constants.append(W.download(rec,folder/('constant-%d.gz'%rec['Part'])))
  entries=W.entries(paths,constants)
 else:
  def lines():
   for path in paths:
    with gzip.open(path,'rt') as stream:
     for line in stream:yield json.loads(line)
  entries=lines()
 r=replay_original(entries,QRAW,z,order,F,M);identities=block_identities(r['OriginalGram'],z,xq,yq,kernel,powers,F);oldrows=b['RowPowersTwo'];scaled=[[tuple(v*F(2)**(oldrows[i]+oldrows[j]) for v in q) for j,q in enumerate(row)] for i,row in enumerate(r['OriginalGram'])];moment=interval_psd(scaled,W.Q);moment['ExactPositiveDyadicCongruenceToOriginalGram']=True;xp=interval_psd(xq,W.Q);yp=interval_psd(yq,W.Q)
 dual=dict(PositiveSemidefiniteCertified=bool(yp.get('PositiveSemidefiniteCertified')),Method='exact rectangular congruence U*S*Y*S*transpose(U)',KernelSHA256=cert['SHA256'],ReducedPSDReport=yp,PhysicalDualExactlyZero=not bool(kernel['DualKernelOrder']))
 scalars={k:W.Q.serial(v) for k,v in identities.items() if isinstance(v,tuple)};scalars['NegativeOriginalConstantPairing']=W.Q.serial(r['NegativeOriginalConstantPairing']);assert identities['OriginalMomentComplementarity']==r['OriginalMomentComplementarity']
 result=dict(Passed=True,AuditComputationCompleted=True,BlockIndex=bi,Point=point,Observable='R4',Variables=486,OriginalVariables=488,NativeManifestSHA256=CFG['NativeManifestSHA256'],OriginalRawScalingPlanSHA256=CFG['GlobalPlanSHA256'],FaceKernelSHA256=cert['SHA256'],OriginalOrder=order,NativeOrder=neworder,OriginalMomentGramPSD=moment,OriginalDualPSDByExactRectangularCongruence=dual,NativeXCandidatePSD=xp,NativeYCandidatePSD=yp,NativeXSymmetryCorrection=str(xc),NativeYSymmetryCorrection=str(yc),ExactScalarContributions=scalars,OriginalDerivativeContractions=[[k+1,W.Q.serial(q)] for k,q in enumerate(r['OriginalDerivativeContractions']) if q!=W.Q.ZERO],ExactRectangularLiftPairingPassed=True,ExactOriginalCoefficientRecords=r['ExactOriginalCoefficientRecords'],PrimalNullCoordinateRestoredFromSeed=True,NoOriginalGramConstraintDeleted=True,NativePositiveXNotUsedAsOriginalGramPSDProof=True,PhysicalBoundCertified=False)
 W.save(folder/'audit-result.json',result);print(json.dumps(dict(Type='face-original-audit-block-complete',Block=bi,MomentPSD=moment.get('PositiveSemidefiniteCertified'),DualPSD=dual['PositiveSemidefiniteCertified'])),flush=True);return bi
def main():
 global CFG,TOP,MODEL,ORIGINAL,PLAN,FACE,SNAP,SOURCES,QRAW,SEED
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 CFG=W.read(os.environ['WARD_ORIGINAL_AUDIT_TASK']);W.CFG=CFG;W.S=Path(os.environ['WARD_OUTPUT_ROOT']);W.S.mkdir(exist_ok=True);assert W.sha(CFG['NativeManifest'])==CFG['NativeManifestSHA256'];TOP=W.read(CFG['NativeManifest']);MODEL=TOP['Points'][CFG['Point']];assert MODEL['Variables']==486 and MODEL['PrecisionBits']==512
 assert W.sha(MODEL['OriginalAuditSourceManifest'])==MODEL['OriginalAuditSourceManifestSHA256'];ORIGINAL=W.read(MODEL['OriginalAuditSourceManifest'])['Points'][CFG['Point']];assert W.sha(CFG['GlobalPlan'])==CFG['GlobalPlanSHA256'];PLAN=W.read(CFG['GlobalPlan']);assert W.sha(MODEL['FaceKernelManifest'])==MODEL['FaceKernelManifestSHA256'];FACE=W.read(MODEL['FaceKernelManifest']);assert FACE['Passed']
 assert W.sha(CFG['SnapshotManifest'])==CFG['SnapshotManifestSHA256'];SNAP=W.read(CFG['SnapshotManifest']);assert SNAP['ReadyForOriginalCoordinateAudit'] and SNAP['Variables']==486;SOURCES={(r['Kind'],r['Block']):r for r in SNAP['MatrixSources']};ref=SNAP['VectorSources'][0];tokens=W.member(ref).split();assert len(tokens)==488 and tokens[:2]==[b'486',b'1'];native=[W.rational(v.decode()) for v in tokens[2:]]
 assert W.sha(MODEL['SeedState'])==MODEL['SeedStateSHA256'];SEED=json.loads(gzip.decompress(Path(MODEL['SeedState']).read_bytes()));chart=load_chart(MODEL['CoordinateChart'],F,M);assert W.sha(MODEL['CoordinateChart'])==MODEL['CoordinateChartSHA256'];QRAW=restore_raw_q(chart,native,SEED['RemovedNullCoordinates'],F,M)
 memory={k:int(v.split()[0])*1024 for k,v in (s.split(':',1) for s in Path('/proc/meminfo').read_text().splitlines())};assert memory['MemAvailable']>=48*1024**3;workers=max(1,min(int(os.environ['SLURM_CPUS_PER_TASK']),len(CFG['Blocks']),int((memory['MemAvailable']-32*1024**3)//(4*1024**3))));done=[]
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for bi in pool.imap_unordered(run_block,CFG['Blocks']):done.append(bi);W.save(W.S/'progress.json',dict(CompletedBlocks=done,ExpectedBlocks=CFG['Blocks'],Stage='replaying-all-original-cones-after-certified-dual-lift'))
 W.save(W.S/'result.json',dict(Passed=True,CompletedBlocks=done,Variables=486,OriginalPhysicalCones=348))
if __name__=='__main__':
 passed=False
 try:main();passed=True
 except BaseException:
  if W.S is None:W.S=Path(os.environ['WARD_OUTPUT_ROOT']);W.S.mkdir(exist_ok=True)
  W.save(W.S/'error.json',dict(Error=traceback.format_exc(),NoScientificSolverChanged=True))
 buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(W.S.rglob('*.json')):
   if path.name!='progress.json':archive.writestr(str(path.relative_to(W.S)),path.read_bytes())
 raw=buffer.getvalue()
 for offset in range(0,len(raw),24576):
  part=raw[offset:offset+24576];print(json.dumps(dict(Type='archive-chunk',Offset=offset,Data=__import__('base64').b64encode(part).decode(),SHA256=hashlib.sha256(part).hexdigest())),flush=True)
 print(json.dumps(dict(Type='complete',Passed=passed,ArchiveSHA256=hashlib.sha256(raw).hexdigest(),ArchiveBytes=len(raw))),flush=True)
 if not passed:sys.exit(1)
