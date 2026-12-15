"""Audit exact full live x/X/Y via the existing original-coordinate math."""
import base64,hashlib,io,json,multiprocessing,os,sys,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
import full_raw_global_x2_original_audit_worker_v1 as AD
A=AD.W
from full_raw_global_x2_audit_math_v1 import restore_global_original_q
from full_raw_live_checkpoint_decode_v1 import decode_group
from flint import fmpq,fmpq_mat,ctx
D=None;CORRECTIONS=None;CFG=None;S=None
def decoded_matrix(reference,order):
 key=(reference['Kind'],reference['Block']);a=D[key];assert len(a)==order and all(len(row)==order for row in a);return a,CORRECTIONS[key]
def run_block(bi):
 result=A.run_block(bi);path=S/('block-%03d'%bi)/'audit-result.json';report=A.read(path)
 report.update(RoundedTextCandidate=False,ExactDyadicCheckpointCandidate=True,LiveCheckpointNotTerminal=True,Generation=CFG['Generation'],NativeSolversUnchanged=True,
  SourceFullCheckpointDirectory=CFG['SourceGroupDirectory'],CheckpointArchiveIntegritySHA256=CFG['CheckpointArchiveIntegritySHA256'])
 A.save(path,report);return result
def main():
 global D,CORRECTIONS,CFG,S
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 CFG=A.read(os.environ['WARD_LIVE_PD_TASK']);S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(exist_ok=True)
 os.environ['WARD_ORIGINAL_AUDIT_TASK']=os.environ['WARD_LIVE_PD_TASK'];AD.configure()
 assert S.parent==Path('/tmp') and S.name.startswith('su3-high-Ward-project-')
 memory={k:int(v.split()[0])*1024 for k,v in (line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())};assert memory['MemAvailable']>=48*1024**3
 assert A.sha(CFG['NativeManifest'])==CFG['NativeManifestSHA256'];A.TOP=A.read(CFG['NativeManifest']);A.CFG=CFG;A.S=S
 assert A.sha(CFG['GlobalPlan'])==CFG['GlobalPlanSHA256'];A.PLAN=A.read(CFG['GlobalPlan']);point=CFG['Point'];m=A.TOP['Points'][point]
 assert A.sha(CFG['CheckpointArchiveIntegrity'])==CFG['CheckpointArchiveIntegritySHA256'];integrity=A.read(CFG['CheckpointArchiveIntegrity'])
 assert integrity['Passed'] and integrity['Results'][point]['Generation']==CFG['Generation'] and integrity['Results'][point]['AllMemberSHA256VerifiedOnLoginHost']
 assert A.sha(Path(CFG['SourceGroupDirectory'])/'result.json')==CFG['FrozenGroupProofSHA256']
 A.X,D,CORRECTIONS,proof=decode_group(CFG['SourceGroupDirectory'],point,CFG['SourceGroup'],CFG['Generation'],m['Orders'],489,CFG['Grid'],fmpq)
 A.X=restore_global_original_q(AD.CHART,A.X,fmpq,fmpq_mat)
 assert proof['CanonicalXHash']==integrity['Results'][point]['CanonicalXHash']
 assert proof['InputManifestSHA256']==CFG['NativeManifestSHA256'] and proof['GlobalPlanSHA256']==CFG['GlobalPlanSHA256']
 p=A.PLAN['Points'][point];mapping=dict(p['PhysicalToNativeBlock']);assert {mapping[bi]-1 for bi in CFG['Blocks']}==set(proof['Blocks'])
 A.SOURCES={(kind,bi):dict(Kind=kind,Block=bi) for kind,bi in D};A.matrix=decoded_matrix
 cpus=int(os.environ.get('SLURM_CPUS_PER_TASK','1'));workers=min(cpus,len(CFG['Blocks']));A.THREADS=max(1,cpus//workers);ctx.prec=1536;ctx.threads=1;results=[]
 if workers==1:results=[run_block(bi) for bi in CFG['Blocks']]
 else:
  with multiprocessing.get_context('fork').Pool(workers) as pool:
   for result in pool.imap_unordered(run_block,CFG['Blocks']):results.append(result);A.save(S/'progress.json',dict(CompletedBlocks=len(results),ExpectedBlocks=len(CFG['Blocks'])))
 A.save(S/'result.json',dict(Passed=True,Point=point,Generation=CFG['Generation'],Blocks=CFG['Blocks'],CompletedBlocks=[r['BlockIndex'] for r in results],
  ExactDyadicCheckpointCandidate=True,LiveCheckpointNotTerminal=True,FullPrimalDualAuditShard=True,PhysicalBoundCertified=False,NativeSolversUnchanged=True))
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
 data=buffer.getvalue()
 for at in range(0,len(data),24576):
  chunk=data[at:at+24576];print(json.dumps(dict(Type='archive-chunk',Offset=at,Data=base64.b64encode(chunk).decode(),SHA256=hashlib.sha256(chunk).hexdigest()),separators=(',',':')),flush=True)
 print(json.dumps(dict(Type='complete',Passed=passed,ArchiveBytes=len(data),ArchiveSHA256=hashlib.sha256(data).hexdigest()),separators=(',',':')),flush=True)
 if not passed:sys.exit(1)
