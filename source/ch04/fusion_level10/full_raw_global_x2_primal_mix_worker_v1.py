"""Recover original PSD witnesses by exact convex mixing with a certified anchor."""
import base64,hashlib,io,json,multiprocessing,os,sys,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
import full_raw_global_x2_original_audit_worker_v1 as AD
from full_raw_primal_mix_math_v1 import evaluate_two_grams,recover_block
from full_raw_original_audit_math import interval_psd
from flint import fmpq as F,fmpq_mat as M,ctx
A=AD.W;S=None;CFG=None;ANCHOR=None

def block(bi):
 point=CFG['Point'];b=A.PLAN['Points'][point]['Blocks'][bi];folder=S/('block-%03d'%bi);folder.mkdir(exist_ok=True)
 prior_ref=CFG['PriorBlockReports'][str(bi)];anchor_ref=CFG['AnchorBlockReports'][str(bi)]
 assert A.sha(prior_ref['Path'])==prior_ref['SHA256'] and A.sha(anchor_ref['Path'])==anchor_ref['SHA256']
 old=A.read(prior_ref['Path']);anchor=A.read(anchor_ref['Path'])
 assert old['Point']==point and old['BlockIndex']==bi and old['Generation']==CFG['Generation']==8
 assert old['NativeManifestSHA256']==CFG['NativeManifestSHA256'] and old['GlobalPlanSHA256']==CFG['GlobalPlanSHA256']
 assert old['CoordinateChartSHA256']==CFG['CoordinateChartSHA256'] and old['OriginalRadiusDerivativeReplayed']
 assert old['CheckpointArchiveIntegritySHA256']==CFG['CheckpointArchiveIntegritySHA256']
 assert anchor['Point']=='0.375' and anchor['BlockIndex']==bi and anchor['Generation']==21
 assert anchor['OriginalMomentGramPSD']['StrictPositiveDefinite'] and anchor['NativeManifestSHA256']==CFG['SourceNativeManifestSHA256'] and anchor['GlobalPlanSHA256']==CFG['SourceGlobalPlanSHA256']
 records=sorted(A.TOP['Points'][point]['OriginalExactPencils'][str(bi)],key=lambda r:r['Part'])
 expected=[r['SHA256'] for r in records]
 assert [r['SHA256'] for r in anchor['SourceOriginalExactParts']]==expected==[r['SHA256'] for r in old['SourceOriginalExactParts']]
 kernel=CFG['KernelCertificates'][str(bi)];assert A.sha(kernel['Path'])==kernel['SHA256']==b['KernelProofSHA256']
 kp=A.read(kernel['Path']);assert kp['Passed'] and kp['Point']==point and kp['Block']==bi and kp['ReducedOrder']==b['Order'] and kp['ExactChartSHA256']==A.PLAN['ChartSHA256']
 if old['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified'):
  result=dict(T='0',PriorCandidatePSDProofReused=True,PSD=old['OriginalMomentGramPSD'],History=[],NontrivialRecovery=True)
 else:
  paths=[A.download(record,folder/('source-%d.exact.jsonl.gz'%record['Part'])) for record in records]
  gc,ga=evaluate_two_grams(A.entries(paths),A.X,ANCHOR,b['RowPowersTwo'],A.Q,M)
  result=recover_block(gc,ga,A.Q,interval_psd)
 report=dict(Passed=True,Point=point,BlockIndex=bi,Generation=CFG['Generation'],**result,
  AnchorStrictPSDProofReused=True,AnchorBlockReport=anchor_ref,PriorBlockReport=prior_ref,
  AnchorCoordinatesExactlyMatched=True,AnchorRadiusU='0',OriginalSourcePartSHA256=expected,
  InputManifestSHA256=CFG['NativeManifestSHA256'],GlobalPlanSHA256=CFG['GlobalPlanSHA256'],CoordinateChartSHA256=CFG['CoordinateChartSHA256'],
  ExactRowCongruencePreservesPSD=True,NoConstraintsDeleted=True,NoBoundCertified=True)
 A.save(folder/'primal-mix-result.json',report)
 print(json.dumps(dict(Type='primal-mix-block-complete',Point=point,Block=bi,T=report['T'])),flush=True)
 return report

def main():
 global S,CFG,ANCHOR
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 CFG=A.read(os.environ['WARD_PRIMAL_MIX_TASK']);S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(exist_ok=True)
 assert S.parent==Path('/tmp') and S.name.startswith('su3-high-Ward-project-')
 memory={k:int(v.split()[0])*1024 for k,v in (line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())};assert memory['MemAvailable']>=48*1024**3
 os.environ['WARD_ORIGINAL_AUDIT_TASK']=os.environ['WARD_PRIMAL_MIX_TASK'];AD.configure()
 assert A.sha(CFG['NativeManifest'])==CFG['NativeManifestSHA256'] and A.sha(CFG['GlobalPlan'])==CFG['GlobalPlanSHA256']
 A.CFG=CFG;A.S=S;A.TOP=A.read(CFG['NativeManifest']);A.PLAN=A.read(CFG['GlobalPlan'])
 assert A.sha(CFG['SnapshotManifest'])==CFG['SnapshotManifestSHA256'];snapshot=A.read(CFG['SnapshotManifest'])
 assert snapshot['Generation']==8 and snapshot['Variables']==489 and snapshot['CheckpointArchiveIntegritySHA256']==CFG['CheckpointArchiveIntegritySHA256']
 A.X=A.vector(snapshot['VectorSources'][0]);ANCHOR=[A.Q.parse(q) for q in AD.CHART['AnchorOriginalQ']]+[A.Q.ZERO]
 # Match the reused strict anchor proof to its actual binary-derived vector.
 assert A.sha(CFG['AnchorSnapshotManifest'])==CFG['AnchorSnapshotManifestSHA256'];old=A.read(CFG['AnchorSnapshotManifest']);ref=old['VectorSources'][0]
 with zipfile.ZipFile(ref['Archive']) as archive:
  raw=archive.read(ref['Member']);meta=json.loads(archive.read('snapshot.json'))
 assert hashlib.sha256(raw).hexdigest()==ref['SHA256'] and meta['InputManifestSHA256']==CFG['SourceNativeManifestSHA256']
 tokens=raw.split();assert tokens[:2]==[b'488',b'1'] and len(tokens)==490
 powers=A.read(CFG['SourceGlobalPlan'])['Points']['0.375']['VariablePowersTwo']
 restored=[(F(token.decode())*F(2)**powers[k+1],F(0)) for k,token in enumerate(tokens[2:])]+[A.Q.ZERO]
 assert restored==ANCHOR,'Reused anchor PSD certificate has different coordinates'
 cpus=int(os.environ.get('SLURM_CPUS_PER_TASK','1'));workers=min(cpus,len(CFG['Blocks']));ctx.prec=1536;ctx.threads=1;results=[]
 if workers==1:results=[block(bi) for bi in CFG['Blocks']]
 else:
  with multiprocessing.get_context('fork').Pool(workers) as pool:
   for result in pool.imap_unordered(block,CFG['Blocks']):results.append(result);A.save(S/'progress.json',dict(CompletedBlocks=len(results),ExpectedBlocks=len(CFG['Blocks'])))
 A.save(S/'result.json',dict(Passed=True,Point=CFG['Point'],Generation=8,CompletedBlocks=[r['BlockIndex'] for r in results],
  LocalT={str(r['BlockIndex']):r['T'] for r in results},OriginalPrimalRecoveryOnly=True,NativeSolversUnchanged=True))

if __name__=='__main__':
 passed=False
 try:main();passed=True
 except BaseException:
  if S is None:S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(exist_ok=True)
  A.save(S/'error.json',dict(Error=traceback.format_exc(),NativeSolversUnchanged=True))
 buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(S.rglob('*.json')):
   if path.name!='progress.json':archive.writestr(str(path.relative_to(S)),path.read_bytes())
 raw=buffer.getvalue()
 for at in range(0,len(raw),24576):
  chunk=raw[at:at+24576];print(json.dumps(dict(Type='archive-chunk',Offset=at,Data=base64.b64encode(chunk).decode(),SHA256=hashlib.sha256(chunk).hexdigest())),flush=True)
 print(json.dumps(dict(Type='complete',Passed=passed,ArchiveBytes=len(raw),ArchiveSHA256=hashlib.sha256(raw).hexdigest())),flush=True)
 if not passed:sys.exit(1)
