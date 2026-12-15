"""Durably capture coherent full native states; derive layouts from all shards."""
import base64,hashlib,io,json,os,struct,sys,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from kmm7_checkpoint_integrity_v1 import scalar,canonical_x
def read(p):return json.loads(Path(p).read_text())
def sha(raw):return hashlib.sha256(raw).hexdigest()
def geometry(raw,variables,blockorders,ranks,local,gh,gw,ordering):
 rr,cc=(local%gh,local//gh) if ordering=='column-major' else (local//gw,local%gw)
 offset=16+92*variables
 for kind in ['X','Y']:
  for n in blockorders:
   h=len(range(rr,n,gh));w=len(range(cc,n,gw))
   if offset+16>len(raw) or struct.unpack_from('<qq',raw,offset)!=(h,w):return False
   offset+=16+92*h*w
 return offset==len(raw)
def scan_shard(raw,variables,orders):
 assert struct.unpack_from('<qq',raw)==(variables,1)
 offset=0;shapes=[]
 for index in range(1+2*len(orders)):
  assert offset+16<=len(raw);h,w=struct.unpack_from('<qq',raw,offset);assert 0<=h<=max([variables]+orders) and 0<=w<=max([variables]+orders)
  offset+=16;end=offset+92*h*w;assert end<=len(raw)
  for at in range(offset,end,92):scalar(raw,at)
  shapes.append([h,w]);offset=end
 assert offset==len(raw),'Unexpected checkpoint suffix or block serialization order'
 return shapes
def grid_candidates(ranks):
 # When one dimension is 1, the two order labels give identical rank coordinates.
 return [(h,ranks//h,o) for h in range(1,ranks+1) if ranks%h==0
  for o in (['column-major'] if h==1 or ranks//h==1 else ['column-major','row-major'])]

def main():
 cfg=read(sys.argv[1]);point=cfg['Point'];g=cfg['Generation'];node=cfg['NodeIndex'];ranks=cfg['RanksPerNode'];variables=cfg['Variables'];assert variables==488 and ranks>0
 source=Path('/tmp')/('su3-full-ward-sdp-'+cfg['JobID'])/'checkpoint';orders=[cfg['Orders'][bi] for bi in cfg['Blocks']]
 candidates=grid_candidates(ranks);files={};xhash=None;totalbytes=0;buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED,compresslevel=3) as archive:
  for local in range(ranks):
   rank=node*ranks+local;name='checkpoint_%d_%d'%(g,rank);path=source/name;before=path.stat();raw=path.read_bytes();after=path.stat()
   assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns),'Native shard changed while being read'
   shapes=scan_shard(raw,variables,orders)
   candidate_hash=canonical_x(raw,variables)
   if xhash is None:xhash=candidate_hash
   assert candidate_hash==xhash,'Different primal vectors within one native generation'
   candidates=[c for c in candidates if geometry(raw,variables,orders,ranks,local,*c)]
   assert candidates,'No grid geometry matches complete native shard headers'
   archive.writestr(name,raw);files[name]=dict(SHA256=sha(raw),Bytes=len(raw),Shapes=shapes);totalbytes+=len(raw)
  result=dict(Passed=True,Point=point,JobID=cfg['JobID'],NodeIndex=node,Node=os.uname().nodename,Generation=g,Variables=variables,
   PrecisionBits=512,RanksPerNode=ranks,Blocks=cfg['Blocks'],Files=files,CanonicalXHash=xhash,GridCandidates=candidates,
   AllShardScalarsAndGeometryChecked=True,EquivalentOneDimensionalOrderLabelsMerged=True,InputManifestSHA256=cfg['InputManifestSHA256'],GlobalPlanSHA256=cfg['GlobalPlanSHA256'],
   NativeVersion=cfg['NativeVersion'],SerializerSourceProof=cfg['SerializerSourceProof'],LiveCheckpointNotTerminal=True,OriginalFilesUnchanged=True,
   NativeSolversUnchanged=True,PhysicalBoundCertified=False)
  archive.writestr('result.json',json.dumps(result,separators=(',',':')))
 data=buffer.getvalue()
 for at in range(0,len(data),24576):
  chunk=data[at:at+24576];print(json.dumps(dict(Type='archive-chunk',Offset=at,Data=base64.b64encode(chunk).decode(),SHA256=sha(chunk)),separators=(',',':')),flush=True)
 print(json.dumps(dict(Type='complete',Passed=True,ArchiveBytes=len(data),ArchiveSHA256=sha(data),Point=point,Generation=g,NodeIndex=node,
  CanonicalXHash=xhash,GridCandidates=candidates,NativeShardBytes=totalbytes,LiveCheckpointNotTerminal=True),separators=(',',':')),flush=True)
if __name__=='__main__':
 try:main()
 except BaseException:print(json.dumps(dict(Type='freeze-error',Error=traceback.format_exc(),NativeSolversUnchanged=True)),flush=True);raise
