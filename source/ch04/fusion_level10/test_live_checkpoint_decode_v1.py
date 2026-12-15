import hashlib,json,struct,sys
from fractions import Fraction as F
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path.insert(0,str(W.parent/'su3-finite-sdp-20261204'))
from full_raw_live_checkpoint_decode_v1 import decode_group
from kmm7_checkpoint_integrity_v1 import canonical_x
root=W/'checkpoint-decode-fixture-v1';root.mkdir(exist_ok=True)
def scalar(value):
 value=F(value)
 if not value:return bytes(92)
 sign=-1 if value<0 else 1;value=abs(value);den=value.denominator;assert den&(den-1)==0;bits=den.bit_length()-1
 if bits:
  mantissa=value.numerator<<(64-bits);count=(mantissa.bit_length()+63)//64;exponent=count-1
 else:mantissa=value.numerator;count=1;exponent=1
 assert count<=10
 return struct.pack('<iq',sign*count,exponent)+mantissa.to_bytes(count*8,'little')+bytes((10-count)*8)
def matrix(h,w,values):return struct.pack('<qq',h,w)+b''.join(scalar(v) for v in values)
x=[F(3,2),F(-5)];X=[[F(2),F(1,2),F(1,4)],[F(1,2),F(3),F(1,8)],[F(1,4),F(1,8),F(4)]];Y=[[F(5),F(1,2),F(0)],[F(1,2),F(6),F(1)],[F(0),F(1),F(7)]];files={}
for rank in range(4):
 rr,cc=rank%2,rank//2;rows=list(range(rr,3,2));cols=list(range(cc,3,2));raw=matrix(2,1,x)
 for a in [X,Y]:raw+=matrix(len(rows),len(cols),[a[i][j] for i in rows for j in cols])
 name='checkpoint_7_'+str(rank);(root/name).write_bytes(raw);files[name]=dict(SHA256=hashlib.sha256(raw).hexdigest(),Bytes=len(raw))
proof=dict(Passed=True,Point='fixture',NodeIndex=0,Generation=7,RanksPerNode=4,GridCandidates=[[2,2,'column-major']],Blocks=[0],Files=files,CanonicalXHash=canonical_x(raw,2))
(root/'result.json').write_text(json.dumps(proof));actual,arrays,corrections,_=decode_group(root,'fixture',0,7,[3],2,[2,2,'column-major'],F)
assert actual==x and arrays[('X',0)]==X and arrays[('Y',0)]==Y and all(v==0 for v in corrections.values())
source=root/'checkpoint_7_0';saved=source.read_bytes();source.write_bytes(saved[:-1])
try:decode_group(root,'fixture',0,7,[3],2,[2,2,'column-major'],F)
except AssertionError:pass
else:raise AssertionError('Changed native shard accepted')
source.write_bytes(saved)
print('Exact signed/dyadic vector, complete distributed X/Y, symmetry, canonical equality and changed-shard rejection passed')
