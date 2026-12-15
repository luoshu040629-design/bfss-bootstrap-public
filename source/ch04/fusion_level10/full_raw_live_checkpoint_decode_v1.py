"""Exact dyadic decoding using observed, fully checked native grid geometry."""
import hashlib,json,struct
from pathlib import Path
from kmm7_checkpoint_integrity_v1 import canonical_x
def read(p):return json.loads(Path(p).read_text())
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def matrix(raw,offset,F):
 assert offset+16<=len(raw);h,w=struct.unpack_from('<qq',raw,offset);assert 0<=h<=10000 and 0<=w<=10000;offset+=16
 assert offset+92*h*w<=len(raw);values=[]
 for _ in range(h*w):
  size,exponent=struct.unpack_from('<iq',raw,offset);count=abs(size);assert count<=10
  if size:
   m=int.from_bytes(raw[offset+12:offset+12+8*count],'little');assert m>>(64*(count-1));v=F(m)*F(2)**(64*(exponent-count));values.append(-v if size<0 else v)
  else:values.append(F(0))
  offset+=92
 return (h,w,values),offset
def vector_from_shard(path,expected_sha,variables,F):
 raw=Path(path).read_bytes();assert hashlib.sha256(raw).hexdigest()==expected_sha;a,end=matrix(raw,0,F);assert a[:2]==(variables,1);return a[2]
def decode_group(directory,point,group,generation,orders,variables,grid,F):
 directory=Path(directory);proof=read(directory/'result.json');assert proof['Passed'] and proof['Point']==point and proof['NodeIndex']==group and proof['Generation']==generation
 gh,gw,ordering=grid;ranks=gh*gw;assert ranks==proof['RanksPerNode'] and grid in proof['GridCandidates'];blocks=proof['Blocks']
 arrays={(kind,bi):[[None]*orders[bi] for _ in range(orders[bi])] for kind in ['X','Y'] for bi in blocks};x=None
 for local in range(ranks):
  rank=group*ranks+local;name='checkpoint_%d_%d'%(generation,rank);raw=(directory/name).read_bytes();rec=proof['Files'][name]
  assert len(raw)==rec['Bytes'] and hashlib.sha256(raw).hexdigest()==rec['SHA256'];a,offset=matrix(raw,0,F);assert a[:2]==(variables,1)
  assert canonical_x(raw,variables)==proof['CanonicalXHash']
  if x is None:x=a[2]
  assert a[2]==x,'Exact primal vector differs across native MPI shards'
  rr,cc=(local%gh,local//gh) if ordering=='column-major' else (local//gw,local%gw)
  for kind in ['X','Y']:
   for bi in blocks:
    n=orders[bi];rows=list(range(rr,n,gh));cols=list(range(cc,n,gw));a,offset=matrix(raw,offset,F);assert a[:2]==(len(rows),len(cols))
    for i,gi in enumerate(rows):
     for j,gj in enumerate(cols):
      assert arrays[(kind,bi)][gi][gj] is None;arrays[(kind,bi)][gi][gj]=a[2][i*len(cols)+j]
  assert offset==len(raw),'Unexpected suffix in complete live checkpoint'
 corrections={}
 for key,a in arrays.items():
  assert all(q is not None for row in a for q in row);change=F(0);bound=max([F(1)]+[abs(q) for row in a for q in row])
  for i in range(len(a)):
   for j in range(i):
    mean=(a[i][j]+a[j][i])/2;change=max(change,abs(a[i][j]-mean),abs(a[j][i]-mean));a[i][j]=a[j][i]=mean
  assert change<=bound/F(10)**120,'Native matrix asymmetry exceeds the serialization consistency guard'
  corrections[key]=change
 return x,arrays,corrections,proof
