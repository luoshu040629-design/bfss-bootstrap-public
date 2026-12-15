"""Lift the fixed-radius original audit to a genuine free-radius model."""
from itertools import zip_longest
from full_raw_rechart_audit_math_v1 import restore_original_q,replay,aggregate

def restore_global_original_q(chart,native_values,F,Matrix):
 assert len(native_values)==len(chart['AnchorOriginalQ'])+1
 return restore_original_q(chart,native_values[:-1],F,Matrix)+[(F(str(native_values[-1])),F(0))]

def original_entries_with_radius(original_entries,radius_entries,Q,radius_index=489):
 for original,radial in zip_longest(original_entries,radius_entries):
  assert original is not None and radial is not None
  i,j,row=original;ri,rj,raw=radial;assert (i,j)==(ri,rj) and all(0<=k<radius_index for k,q in row)
  value=Q.parse(raw)
  yield i,j,list(row)+([[radius_index,Q.serial(value)]] if value!=Q.ZERO else [])

def objective(sign,radius_index=489):
 assert sign in [1,-1]
 return [[0,[str(3*sign)+'/8','0']],[radius_index,[str(sign),'0']]]
