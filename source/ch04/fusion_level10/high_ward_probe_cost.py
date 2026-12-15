"""Conservative split-work scores; probe choices never change the basis."""
from collections import Counter
def split_cost(mon):
 cost=1
 for seq in mon[:2]:
  for n in Counter(seq).values():cost*=n+1
 return cost
def support_mask(mon):
 mask=0
 for seq,offset,dimension in zip(mon,(0,72,144),(72,72,128)):
  for i in seq:
   assert 0<=i<dimension
   mask|=1<<(offset+i)
 return mask
