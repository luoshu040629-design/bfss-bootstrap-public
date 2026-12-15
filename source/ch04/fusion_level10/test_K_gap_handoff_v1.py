"""Exercise archive tampering rejection and cancel-before-transition ordering."""
import ast,base64,hashlib,io,json,os,sys,tempfile,types,zipfile
from fractions import Fraction as F
from pathlib import Path
if os.name=='nt':sys.modules['fcntl']=types.SimpleNamespace()
import K_interval_gap_capture_controller_v1 as C
from K_interval_native_dispatch_v1 import phase_ready

W=Path(__file__).resolve().parent
tree=ast.parse((W/'K_interval_gap_replay_worker_v1.py').read_text(encoding='utf-8'));functions=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['q','gap_guard']];space={'F':F,'Fraction':F};exec(compile(ast.Module(body=functions,type_ignores=[]),'exact_gap_guard','exec'),space);gap=space['gap_guard']
assert gap(F(2,5),F(2,5)+F(1,10**12),F(2,5),F(2,5)+F(1,10**12),F(0),F)[0]<F(1,10**7)
assert gap(F(2,5),F(1,2),F(2,5),F(1,2),F(0),F)[0]>F(1,10**7),'An old binary cannot borrow a later small logged gap'
assert gap(F(1),F(1),F(1),F(1),F(1,100),F)[0]>F(1,10**7),'Asymmetry envelope ignored'
with tempfile.TemporaryDirectory() as temporary:
 root=Path(temporary);fixture=W/'checkpoint-decode-fixture-v1';proof=json.loads((fixture/'result.json').read_text());proof.update(JobID='123',Variables=2,InputManifestSHA256='fixture-input');task={k:proof[k] for k in ['JobID','Point','Generation','NodeIndex','Variables','RanksPerNode','InputManifestSHA256']};buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as z:
  for name in proof['Files']:z.writestr(name,(fixture/name).read_bytes())
  z.writestr('result.json',json.dumps(proof))
 raw=buffer.getvalue();last=dict(Type='complete',Passed=True,Point=proof['Point'],Generation=7,NodeIndex=0,ArchiveBytes=len(raw),ArchiveSHA256=hashlib.sha256(raw).hexdigest());chunk=dict(Type='archive-chunk',Offset=0,Data=base64.b64encode(raw).decode(),SHA256=hashlib.sha256(raw).hexdigest());(root/'node.stdout').write_text(json.dumps(chunk)+'\n'+json.dumps(last)+'\n');source=C.collect_node(root,'node',task);assert source['ArchiveSHA256']==last['ArchiveSHA256']
 manifest=root/'capture-manifest.json';manifest.write_text('{}');record=dict(JobID='123',Name='su3-high-Ward-Kinterval-fixture-lower-v1',NativeManifestSHA256='fixture-input',Point='fixture',Sense='lower');digest=C.sha(manifest);replay=dict(CaptureManifestSHA256=digest,NativeManifestSHA256='fixture-input',GapQualified=True)
 intent=dict(AllFullBinaryShardsSHA256Verified=True,CapturedGenerationGapQualified=True,NativeManifestSHA256='fixture-input',CaptureManifest=str(manifest),CaptureManifestSHA256=digest,GapReplay=replay,Sources={'0':source},Generation=7);calls=[];counter={'queue':0}
 def fake(args):
  calls.append(args)
  if args[0].endswith('squeue'):
   counter['queue']+=1;return '123|'+record['Name']+'|RUNNING\n' if counter['queue']==1 else ''
  assert args[0].endswith('scancel') and args[1]=='123';assert (root/'gap-cancel-request.json').is_file();assert not (root/'phase-transition.json').is_file();return ''
 C.command=fake
 invalid=dict(intent,CapturedGenerationGapQualified=False)
 try:C.finalize(root,record,invalid)
 except AssertionError:pass
 else:raise AssertionError('Unqualified state was accepted')
 assert not calls
 saved=Path(source['Archive']).read_bytes();Path(source['Archive']).write_bytes(saved[:-1])
 try:C.finalize(root,record,intent)
 except AssertionError:pass
 else:raise AssertionError('Changed binary archive was accepted')
 assert not calls;Path(source['Archive']).write_bytes(saved);C.finalize(root,record,intent);assert phase_ready(root);assert [v[0].split('/')[-1] for v in calls]==['squeue','scancel','squeue']
print('Full archive identity/SHA, old-generation gap rejection, symmetry envelope and durable-before-cancel ordering passed')
