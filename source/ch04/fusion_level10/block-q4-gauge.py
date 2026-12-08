"""Exact global Q4 congruence, streamed one sparse rectangular block at a time."""
import sys
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parent;sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
from flint import fmpq,fmpq_mat
class Gauge:
 def __init__(self,n):
  self.n=n;self.parent=list(range(n));self.weight=[0]*n;self.rank=[0]*n;self.entries=0
 def find(self,x):
  if self.parent[x]!=x:
   root,w=self.find(self.parent[x]);self.weight[x]^=w;self.parent[x]=root
  return self.parent[x],self.weight[x]
 def union(self,a,b,c):
  ra,wa=self.find(a);rb,wb=self.find(b)
  if ra==rb:assert wa^wb==c,('inconsistent exact coefficient class',a,b,c);return
  if self.rank[ra]<self.rank[rb]:ra,rb=rb,ra
  self.parent[rb]=ra;self.weight[rb]=wa^wb^c
  if self.rank[ra]==self.rank[rb]:self.rank[ra]+=1
 def add(self,p,row_start=0,col_start=0):
  assert p['Passed'] and p['ExactCoefficientReplay'] and p['IndexBase']==1
  pos=np.asarray(p['Positions'],dtype=np.int64);self.entries+=len(pos)
  if len(pos)==0:return
  pos-=1;cat=np.asarray([x[0] for x in p['Catalog']],dtype=np.uint8);cls=cat[np.asarray(p['ValueIndices'],dtype=np.int64)-1]
  assert len(cls)==len(pos);nr,nc=p['Shape'];assert row_start+nr<=self.n and col_start+nc<=self.n
  assert np.all(pos>=0) and np.all(pos[:,0]<nr) and np.all(pos[:,1]<nc)
  while True:
   ar=np.asarray([self.find(row_start+i) for i in range(nr)],dtype=np.int64);ac=np.asarray([self.find(col_start+i) for i in range(nc)],dtype=np.int64)
   roots_a=ar[pos[:,0],0];roots_b=ac[pos[:,1],0];different=roots_a!=roots_b;residual=ar[pos[:,0],1]^ac[pos[:,1],1]^cls
   assert not np.any(residual[~different]),'every already connected coefficient must replay exactly'
   edges=np.flatnonzero(different)
   if not len(edges):break
   # At most nr+nc unions per pass, regardless of the millions of dense entries.
   first_a=np.unique(roots_a[edges],return_index=True)[1];first_b=np.unique(roots_b[edges],return_index=True)[1]
   selected=edges[np.unique(np.concatenate((first_a,first_b)))]
   for e in selected:self.union(row_start+int(pos[e,0]),col_start+int(pos[e,1]),int(cls[e]))
 def labels(self):return [self.find(i)[1] for i in range(self.n)]
def rational_block(p,row_labels,col_labels):
 assert p['Shape']==[len(row_labels),len(col_labels)] and p['ExactCoefficientReplay']
 out=fmpq_mat(*p['Shape'])
 for (i,j),v in zip(p['Positions'],p['ValueIndices']):
  a=row_labels[i-1];b=col_labels[j-1];c,num,den=p['Catalog'][v-1];ip=a//2+b//2+c//2;rp=a%2+b%2+c%2
  assert ip%2==rp%2==0,'Gamma^dagger M Gamma is exactly rational'
  factor=(-1)**(a//2+ip//2)*2**(rp//2);out[i-1,j-1]=fmpq(int(num)*factor,int(den))
 return out
