"""Exact coefficient access to a star product with a short frozen right row."""
import itertools
from collections import defaultdict
from functools import lru_cache
try:from .high_ward_reverse_functional import remove,submultisets
except ImportError:from high_ward_reverse_functional import remove,submultisets

class RightStarIndex:
 def __init__(self,right,ward,Q,left_grades,zero_contact_fastpath=False):
  self.right=right;self.W=ward;self.Q=Q;self.grades=set(map(tuple,left_grades));self.groups=defaultdict(lambda:defaultdict(set))
  self.zero_contact_fastpath=zero_contact_fastpath
  try:from .high_ward_probe_cost import support_mask
  except ImportError:from high_ward_probe_cost import support_mask
  self.masks={mon:support_mask(mon) for mon in right}
  totals={sum(n*w for n,w in zip(left,(2,4,3)))+ward.weight(mon) for left in self.grades for mon in right}
  self.zero_contact_weight=next(iter(totals)) if len(totals)==1 else None
  bars=[ward.B.action()[k]['bar'] for k in 'xpf']
  for mon in right:
   for selected in itertools.product(*(submultisets(s) for s in mon)):
    remaining=tuple(remove(s,a) for s,a in zip(mon,selected))
    contacts=(tuple(bars[1][i] for i in selected[1]),tuple(bars[0][i] for i in selected[0]),tuple(bars[2][i] for i in selected[2]))
    self.groups[tuple(map(len,remaining))][remaining].add((mon,contacts))
 @lru_cache(maxsize=4000)
 def candidates(self,output):
  if self.zero_contact_fastpath and self.W.weight(output)==self.zero_contact_weight:
   try:from .high_ward_probe_cost import support_mask
   except ImportError:from high_ward_probe_cost import support_mask
   mask=support_mask(output);out=[]
   for right in self.right:
    # A per-monomial support test is safe. A component's union support is
    # not a necessary subset of an individual output and must not be used.
    if self.masks[right]&~mask:continue
    left=tuple(remove(s,r) for s,r in zip(output,right))
    if any(s is None for s in left) or tuple(map(len,left)) not in self.grades:continue
    sign=(-1)**sum(a>b for a in left[2] for b in right[2])
    out.append((left,right,self.Q.scale(self.Q.ONE,sign)))
   return tuple(out)
  pairs=set()
  for grade,lookup in self.groups.items():
   if any(n>len(s) for n,s in zip(grade,output)):continue
   for remaining in itertools.product(*(sorted(set(itertools.combinations(s,n))) for s,n in zip(output,grade))):
    entries=lookup.get(remaining)
    if not entries:continue
    rest=tuple(remove(s,a) for s,a in zip(output,remaining))
    for rmon,contacts in entries:
     left=tuple(tuple(sorted(a+b)) for a,b in zip(rest,contacts))
     if tuple(map(len,left)) in self.grades and len(set(left[2]))==len(left[2]):pairs.add((left,rmon))
  out=[]
  for left,right in sorted(pairs):
   value=self.W.product({left:self.Q.ONE},{right:self.Q.ONE}).get(output,self.Q.ZERO)
   if any(value):out.append((left,right,value))
  return tuple(out)

def canonical_regression(ward,Q):
 """Use complete products to check duplicate contacts and all quantum orders."""
 x=next(i for i,j in enumerate(ward.B.action()['x']['bar']) if i==j);f=0;fb=ward.B.action()['f']['bar'][f]
 left={((x,x),(x,),(f,)):Q.ONE,((x,),(x,x),(fb,)):Q.parse(['1','1','-1','2'])}
 right={((x,),(x,),(fb,)):Q.ONE,((x,),(x,),(f,)):Q.parse(['2','-1','1','0'])}
 direct=ward.product(left,right);index=RightStarIndex({m:[] for m in right},ward,Q,{tuple(map(len,m)) for m in left})
 for mon,expected in direct.items():
  value=Q.ZERO
  for lm,rm,c in index.candidates(mon):value=Q.add(value,Q.mul(c,Q.mul(left.get(lm,Q.ZERO),right[rm])))
  assert value==expected,'Reverse star-product index lost or duplicated a quantum contact'
 assert len({ward.weight(m) for m in direct})>=3
 return len(direct)
