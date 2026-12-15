"""Exact coefficient pullback of the principal first-order Q derivation.

Only output weight d(source)+1 uses this path. Lower quantum layers retain
the canonical Moyal--Clifford reverse index, including triple contacts.
"""
import itertools
import hashlib,json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
try:
 from .high_ward_row_action import RowSuperderivation
 from .high_ward_reverse_functional import remove
except ImportError:
 from high_ward_row_action import RowSuperderivation
 from high_ward_reverse_functional import remove
def backend_hashes():
 return {name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() for name in ['high_ward_probe_cost.py','high_ward_principal_pullback.py','high_ward_reverse_index.py','high_ward_short_star_index.py','high_ward_local_action_projection.py','high_ward_singlet_boundary_coefficients.py']}
def enabled():
 p=Path('/home/yangzhenb/bfss-su3-recovery-20261203/high-ward-20261209/graded-projection-gate-result-v1.json')
 if not p.is_file():return False
 d=json.loads(p.read_text());return bool(d.get('Passed') and d.get('SourceSHA256')==backend_hashes())
class PrincipalPullback:
 def __init__(self,generator,ward,hbar=Fraction(1,3)):
  self.W=ward;self.rules={};self.grades=set();action=RowSuperderivation(generator,ward,hbar)
  for kind,physical in action.by_primitive:
   for replacement,q in action.primitive(kind,physical).items():
    self.rules.setdefault(replacement,[]).append((kind,physical,q));self.grades.add(tuple(map(len,replacement)))
 def coefficient(self,output,source_grade):
  W=self.W;out={}
  for grade in self.grades:
   if any(n>len(s) for s,n in zip(output,grade)):continue
   choices=[sorted(set(itertools.combinations(s,n))) for s,n in zip(output,grade)]
   for replacement in itertools.product(*choices):
    rules=self.rules.get(replacement)
    if not rules:continue
    rest=tuple(remove(s,r) for s,r in zip(output,replacement))
    sort_sign=(-1)**sum(a>b for a in replacement[2] for b in rest[2])
    for kind,physical,q in rules:
     if kind==2 and physical in rest[2]:continue
     before=list(rest);before[kind]=tuple(sorted(before[kind]+(physical,)));before=tuple(before)
     if tuple(map(len,before))!=tuple(source_grade):continue
     factor=((-1)**before[2].index(physical) if kind==2 else before[kind].count(physical))*sort_sign
     W.P.addto(out,before,tuple(factor*x for x in q))
  return W.P.clean(out)
