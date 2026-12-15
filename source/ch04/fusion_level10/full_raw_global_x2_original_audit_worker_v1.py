"""Use the production full-cone auditor with an explicit inverse-chart adapter."""
import base64,hashlib,io,json,os,sys,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
import full_raw_global_x2_original_audit_base_v1 as W
from full_raw_rechart_audit_math_v1 import load_chart,replay
from full_raw_global_x2_audit_math_v1 import restore_global_original_q,original_entries_with_radius
from flint import fmpq as F,fmpq_mat as M
CHART=None;CHART_SHA=None

def configure():
 global CHART,CHART_SHA
 cfg=W.read(os.environ['WARD_ORIGINAL_AUDIT_TASK']);CHART_SHA=cfg['CoordinateChartSHA256'];assert W.sha(cfg['CoordinateChart'])==CHART_SHA
 CHART=load_chart(cfg['CoordinateChart'],F,M)
 assert CHART['InputManifestSHA256']==cfg['SourceNativeManifestSHA256'] and CHART['GlobalPlanSHA256']==cfg['SourceGlobalPlanSHA256']
 assert W.sha(cfg['SourceNativeManifest'])==cfg['SourceNativeManifestSHA256'] and W.sha(cfg['SourceGlobalPlan'])==cfg['SourceGlobalPlanSHA256']
 plan=W.read(cfg['GlobalPlan']);assert plan['CoordinateChartSHA256']==CHART_SHA and plan['Points'][cfg['Point']]['VariablePowersTwo']==[0]*490
 original_vector=W.vector;original_save=W.save;original_entries=W.entries
 def vector(reference):return restore_global_original_q(CHART,original_vector(reference),F,M)
 def adapted_replay(entries,original_q,native_X,native_Y,variable_powers,row_powers,Q,matrix_factory=None,batch_rows=32):
  assert variable_powers==[0]*490
  return replay(entries,original_q,native_X,native_Y,row_powers,Q,matrix_factory,batch_rows)
 def save(path,data):
  data=dict(data)
  if Path(path).name=='audit-result.json':data.update(CoordinateChartSHA256=CHART_SHA,ExactQuadraticOriginalCandidate=True,InverseChartAppliedBeforeOriginalPencilReplay=True,
   OriginalApproximateDualUsesUnshiftedSourceConstant=True,OriginalRadiusDerivativeReplayed=True,RadiusDerivativeVariableIndex=489)
  return original_save(path,data)
 def entries(paths):
  bi=int(Path(paths[0]).parent.name.split('-')[1]);records={r['Part']:r for r in cfg['RadiusDerivatives'][str(bi)]}
  for path in paths:
   part=int(Path(path).name.split('-')[1].split('.')[0]);record=records[part]
   radius=W.download(record,Path(path).parent/('source-radius-%d.exact.jsonl.gz'%part))
   yield from original_entries_with_radius(original_entries([path]),original_entries([radius]),W.Q,489)
 W.vector=vector;W.replay=adapted_replay;W.save=save;W.entries=entries

if __name__=='__main__':
 passed=False
 try:configure();W.main();passed=True
 except BaseException:
  if W.S is None:W.S=Path(os.environ['WARD_OUTPUT_ROOT']);W.S.mkdir(exist_ok=True)
  W.save(W.S/'error.json',dict(Error=traceback.format_exc(),NativeSolversUnchanged=True))
 buffer=io.BytesIO();files=[]
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(W.S.rglob('*.json')):
   if path.name=='progress.json':continue
   rel=str(path.relative_to(W.S));data=path.read_bytes();archive.writestr(rel,data);files.append(dict(Path=rel,SHA256=hashlib.sha256(data).hexdigest(),Bytes=len(data)))
 raw=buffer.getvalue()
 for at in range(0,len(raw),24576):
  part=raw[at:at+24576];print(json.dumps(dict(Type='archive-chunk',Offset=at,Data=base64.b64encode(part).decode(),SHA256=hashlib.sha256(part).hexdigest()),separators=(',',':')),flush=True)
 print(json.dumps(dict(Type='complete',Passed=passed,ArchiveSHA256=hashlib.sha256(raw).hexdigest(),ArchiveBytes=len(raw),Files=files),separators=(',',':')),flush=True)
 if not passed:sys.exit(1)
