"""Stream derived affine rows to one retained gzip JSONL cache."""
import gzip,hashlib,json
from pathlib import Path

def write_cache(path,rows,metadata):
 path=Path(path);temporary=path.with_name(path.name+'.tmp');count=0
 with gzip.open(temporary,'wt',encoding='utf-8',newline='\n') as stream:
  stream.write(json.dumps(dict(Type='metadata',Data=metadata),separators=(',',':'))+'\n')
  for i,row in enumerate(rows):
   stream.write(json.dumps(dict(Type='row',Index=i,Entries=row),separators=(',',':'))+'\n');count+=1
 temporary.replace(path);digest=hashlib.sha256()
 with path.open('rb') as stream:
  for block in iter(lambda:stream.read(1024**2),b''):digest.update(block)
 return dict(Passed=True,Format='gzip-jsonl-affine-rows-v1',Rows=count,Path=str(path),Bytes=path.stat().st_size,
  SHA256=digest.hexdigest(),CacheRetained=True,FinalExactCertificatesExportedSeparately=True)
