"""Preserve a coherent terminal x/X/Y state before the Slurm allocation ends."""
import base64,hashlib,io,json,re,zipfile
from pathlib import Path
def digest_file(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for data in iter(lambda:stream.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def emit_snapshot(root,point,node,job,return_code,emit,source_manifest=None):
 root=Path(root);paths=[]
 for name in ['out/out.txt','out/x.txt','out/iterations.json','input-ready.json']:
  p=root/name
  if p.is_file():paths.append(p)
 for p in (root/'out').glob('*.txt'):
  if re.fullmatch(r'[XY]_matrix_\d+\.txt',p.name):paths.append(p)
 paths=sorted(set(paths));files=[];buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED,compresslevel=3) as archive:
  for p in paths:
   rel=str(p.relative_to(root)).replace('\\','/');before=digest_file(p);archive.write(p,rel);assert digest_file(p)==before,'Terminal solver file changed during capture'
   files.append(dict(Path=rel,Bytes=p.stat().st_size,SHA256=before))
  metadata=dict(Point=point,Node=node,JobID=job,ReturnCode=return_code,Files=files,
   CapturedAfterNativeProcessReturned=True,InputManifestSHA256=digest_file(source_manifest) if source_manifest else None,
   RoundedTextCandidate=True,PhysicalBoundCertified=False)
  archive.writestr('snapshot.json',json.dumps(metadata,separators=(',',':')))
 data=buffer.getvalue()
 for offset in range(0,len(data),1024):
  chunk=data[offset:offset+1024];emit(dict(Type='sdp-audit-snapshot-chunk',Point=point,Node=node,JobID=job,Offset=offset,
   Data=base64.b64encode(chunk).decode(),SHA256=hashlib.sha256(chunk).hexdigest()))
 receipt=dict(Type='sdp-audit-snapshot-complete',Point=point,Node=node,JobID=job,ArchiveBytes=len(data),
  ArchiveSHA256=hashlib.sha256(data).hexdigest(),FileCount=len(files),CapturedAfterNativeProcessReturned=True,PhysicalBoundCertified=False)
 emit(receipt);return receipt
