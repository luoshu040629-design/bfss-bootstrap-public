"""Use the original or exact-radius auditor as appropriate for each max-K point."""
import base64,hashlib,io,json,os,sys,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
point=json.loads(Path(os.environ['WARD_ORIGINAL_AUDIT_TASK']).read_text())['Point']
if point=='0.375':import full_raw_original_audit_worker_v1 as A
else:import full_raw_radius_original_audit_worker_v1 as A
if __name__=='__main__':
 passed=False
 try:A.main();passed=True
 except BaseException:
  if A.S is None:A.S=Path(os.environ['WARD_OUTPUT_ROOT']);A.S.mkdir(exist_ok=True)
  A.save(A.S/'error.json',dict(Error=traceback.format_exc(),NativeSolversUnchanged=True))
 buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(A.S.rglob('*.json')):
   if path.name!='progress.json':archive.writestr(str(path.relative_to(A.S)),path.read_bytes())
 raw=buffer.getvalue()
 for at in range(0,len(raw),24576):
  chunk=raw[at:at+24576];print(json.dumps(dict(Type='archive-chunk',Offset=at,Data=base64.b64encode(chunk).decode(),SHA256=hashlib.sha256(chunk).hexdigest())),flush=True)
 print(json.dumps(dict(Type='complete',Passed=passed,ArchiveBytes=len(raw),ArchiveSHA256=hashlib.sha256(raw).hexdigest())),flush=True)
 if not passed:sys.exit(1)
