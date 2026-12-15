"""Exercise the actual global capture parser for both production rank counts."""
import struct,sys
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path[:0]=[str(W),str(W.parent/'su3-finite-sdp-20261204')]
from full_raw_global_x2_live_checkpoint_worker_v1 import geometry,scan_shard
from kmm7_checkpoint_integrity_v1 import canonical_x

def shard(local,height,width,orders):
 rr,cc=local%height,local//height
 chunks=[struct.pack('<qq',489,1),bytes(92*489)]
 for kind in ['X','Y']:
  for n in orders:
   h=len(range(rr,n,height));w=len(range(cc,n,width));chunks.extend([struct.pack('<qq',h,w),bytes(92*h*w)])
 return b''.join(chunks)

for ranks in [10,26]:
 orders=[9,20];candidates=[(h,ranks//h,o) for h in range(1,ranks+1) if ranks%h==0 for o in ['column-major','row-major']];hashes=set()
 for local in range(ranks):
  raw=shard(local,2,ranks//2,orders);assert len(scan_shard(raw,489,orders))==5;hashes.add(canonical_x(raw,489))
  candidates=[c for c in candidates if geometry(raw,489,orders,ranks,local,*c)]
  for bad in [raw[:-1],raw+b'0']:
   try:scan_shard(bad,489,orders)
   except AssertionError:pass
   else:raise AssertionError('Incomplete framing or suffix was accepted')
 assert candidates==[(2,ranks//2,'column-major')],candidates
 assert len(hashes)==1
print('489 variables, all 10/26 rank headers, unique observed grids, canonical x and EOF checks passed')
