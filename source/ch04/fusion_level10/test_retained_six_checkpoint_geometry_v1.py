import struct,sys
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path[:0]=[str(W),str(W.parent/'su3-finite-sdp-20261204')]
from retained_six_checkpoint_worker_v1 import geometry,scan_shard,grid_candidates
for height,width in [(37,1),(1,37),(13,2),(2,13)]:
 ranks=height*width;orders=[9,20];candidates=grid_candidates(ranks)
 for local in range(ranks):
  rr,cc=local%height,local//height;chunks=[struct.pack('<qq',488,1),bytes(92*488)]
  for kind in ['X','Y']:
   for n in orders:
    h=len(range(rr,n,height));w=len(range(cc,n,width));chunks.extend([struct.pack('<qq',h,w),bytes(92*h*w)])
  raw=b''.join(chunks);assert len(scan_shard(raw,488,orders))==5
  candidates=[c for c in candidates if geometry(raw,488,orders,ranks,local,*c)]
 assert candidates==[(height,width,'column-major')],candidates
print('Full 488-variable shard geometry identifies prime-37 and 26-rank grids without guessing order labels')
