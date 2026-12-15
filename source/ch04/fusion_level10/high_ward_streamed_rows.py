"""Read selected rows of a large generated JSON object with bounded buffers."""
import codecs,hashlib,json,re
from pathlib import Path

def read_selected(path,indices,convert=lambda row:row,progress=lambda **kw:None,chunk_size=65536):
 wanted=set(indices);assert len(wanted)==len(indices) and all(isinstance(i,int) and i>=0 for i in indices)
 assert chunk_size>=1
 decoder=json.JSONDecoder();utf8=codecs.getincrementaldecoder('utf-8')();digest=hashlib.sha256();size=0;ended=False
 output=[];found=[];total=0
 with Path(path).open('rb') as stream:
  def more(n):
   nonlocal size,ended
   raw=stream.read(n);digest.update(raw);size+=len(raw)
   if not raw:ended=True
   return utf8.decode(raw,final=not raw)
  buf=''
  while True:
   match=re.search(r'"Rows"\s*:\s*\[',buf)
   if match:break
   if ended or len(buf)>1024**2:raise ValueError('Missing top-level Rows array')
   buf+=more(chunk_size)
  prefix=buf[:match.end()-1];json.loads(prefix+'null}')
  buf=buf[match.end():];expect_row=True
  while True:
   buf=buf.lstrip()
   if not buf:
    if ended:raise ValueError('Truncated row array')
    buf+=more(chunk_size);continue
   if buf[0]==']':
    if expect_row and total:raise ValueError('Trailing row comma')
    tail=buf[1:]
    while not ended:
     tail+=more(chunk_size)
     if len(tail)>16*1024**2:raise ValueError('Oversized non-row metadata')
    metadata=json.loads(prefix+'null'+tail);assert metadata.pop('Rows') is None
    break
   if not expect_row:
    if buf[0]!=',':raise ValueError('Missing row comma')
    buf=buf[1:];expect_row=True;continue
   if buf[0]!='[':raise ValueError('Expected a row array')
   while True:
    try:row,end=decoder.raw_decode(buf);break
    except json.JSONDecodeError:
     if ended:raise
     # Geometric growth bounds repeated C-decoder scans for multi-MB rows.
     buf+=more(max(chunk_size,len(buf)))
   if not isinstance(row,list):raise ValueError('Expected a row array')
   if total in wanted:output.append(convert(row));found.append(total)
   total+=1;buf=buf[end:];expect_row=False
   if total%32==0:progress(ScannedRows=total,SelectedRows=len(output),ReadBytes=size)
 assert set(found)==wanted,'Selected row index is outside the cached array'
 return output,metadata,dict(Passed=True,InputRows=total,SelectedRows=len(found),SelectedInputIndices=found,
  FileBytes=size,FileSHA256=digest.hexdigest(),AllInputRowsScanned=True,UnselectedRowsConverted=False)
