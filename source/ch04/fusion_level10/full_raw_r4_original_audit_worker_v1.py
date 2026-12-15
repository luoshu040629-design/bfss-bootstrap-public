"""Audit the full original R4 pencil, with the actual native coordinate adapter."""
import base64,hashlib,io,json,os,sys,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
cfg=json.loads(Path(os.environ['WARD_ORIGINAL_AUDIT_TASK']).read_text());m=json.loads(Path(cfg['NativeManifest']).read_text())['Points'][cfg['Point']]
if m.get('OriginalConstantPencils'):import full_raw_radius_original_audit_worker_v1 as W
else:import full_raw_original_audit_worker_v1 as W

def configure():
 assert W.sha(m['ExactObjectivePath'])==m['ExactObjectiveSHA256'] and m['Observable']=='R4'
 original_save=W.save
 if m.get('CoordinateChart'):
  from full_raw_rechart_audit_math_v1 import load_chart,restore_original_q,replay
  from flint import fmpq as F,fmpq_mat as M
  assert W.sha(m['CoordinateChart'])==m['CoordinateChartSHA256'];chart=load_chart(m['CoordinateChart'],F,M);original_vector=W.vector
  def vector(ref):return restore_original_q(chart,original_vector(ref),F,M)
  def adapted(entries,q,x,y,vp,rp,Q,matrix_factory=None,batch_rows=32):
   assert vp==[0]*489;return replay(entries,q,x,y,rp,Q,matrix_factory,batch_rows)
  W.vector=vector;W.replay=adapted
 def save(path,data):
  data=dict(data)
  if Path(path).name=='audit-result.json':data.update(Observable='R4',ExactR4ObjectiveSHA256=m['ExactObjectiveSHA256'],CoordinateChartSHA256=m.get('CoordinateChartSHA256'),InverseChartAppliedBeforeOriginalPencilReplay=bool(m.get('CoordinateChart')),NoKObjectiveCertificationReused=True)
  return original_save(path,data)
 W.save=save

if __name__=='__main__':
 passed=False
 try:configure();W.main();passed=True
 except BaseException:
  if W.S is None:W.S=Path(os.environ['WARD_OUTPUT_ROOT']);W.S.mkdir(exist_ok=True)
  W.save(W.S/'error.json',dict(Error=traceback.format_exc(),NativeSolversUnchanged=True))
 buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(W.S.rglob('*.json')):
   if path.name!='progress.json':archive.writestr(str(path.relative_to(W.S)),path.read_bytes())
 raw=buffer.getvalue()
 for at in range(0,len(raw),24576):
  part=raw[at:at+24576];print(json.dumps(dict(Type='archive-chunk',Offset=at,Data=base64.b64encode(part).decode(),SHA256=hashlib.sha256(part).hexdigest())),flush=True)
 print(json.dumps(dict(Type='complete',Passed=passed,ArchiveSHA256=hashlib.sha256(raw).hexdigest(),ArchiveBytes=len(raw))),flush=True)
 if not passed:sys.exit(1)
