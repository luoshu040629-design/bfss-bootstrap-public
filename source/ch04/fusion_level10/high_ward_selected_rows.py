"""Evaluate requested PBW multiplicity rows without constructing other rows.

Every prefix row needed by a retained coefficient-array entry is kept.
Only unused multiplicity outputs are pruned; no CG component or contact is
approximated. The full oracle remains available for independent replay.
"""
from functools import lru_cache

class SelectedRowOracle:
 def __init__(self,base):
  self.base=base;self.row_slots=0;self.retained_row_slots=0
  self.component_rows=lru_cache(maxsize=150000)(self._component_rows)
  self.selected_columns=lru_cache(maxsize=30000)(self._selected_columns)
 def __getattr__(self,name):return getattr(self.base,name)
 def _selected_columns(self,sid,array,wanted):
  rows=self.sym.array_rows(self.sym.sector(sid),array);out={}
  self.row_slots+=len(rows);self.retained_row_slots+=sum(row in rows for row in wanted)
  for row in wanted:
   for previous,q in rows.get(row,[]):out.setdefault(previous,[]).append((row,q))
  return out
 def _component_rows(self,sid,ci,si,mon,wanted):
  if not wanted:return ()
  if sid=='vacuum':return tuple((row,q) for row,q in self.base.component(sid,ci,si,mon) if row in wanted)
  d=self.sym.sector(sid)
  if list(map(len,mon))!=d['Grade']:return ()
  expected=self.rep_weight('color',tuple(d['Color']),ci)+self.rep_weight('spin',tuple(d['Spin']),si)
  if self.weight(mon)!=expected:return ()
  if d['BaseField'] is not None:return tuple((row,q) for row,q in self.base.component(sid,ci,si,mon) if row in wanted)
  group=2 if d['Grade'][2] else 1 if d['Grade'][1] else 0;Q=self.Q;out={}
  for ri,rec in enumerate(d['Records']):
   cols=self.selected_columns(sid,rec['CoefficientArray'],wanted)
   if not cols:continue
   prefix_wanted=tuple(sorted(cols))
   for physical in set(mon[group]):
    previous=list(mon);seq=list(mon[group]);seq.remove(physical);previous[group]=tuple(seq)
    sign=(-1)**sum(i>physical for i in seq) if group==2 else 1
    for pc,ps,factor in self.base.prefix_components(sid,ri,ci,si,physical):
     for pr,q in self.component_rows(rec['PrefixSectorID'],pc,ps,tuple(previous),prefix_wanted):
      value=Q.scale(Q.mul(factor,q),sign)
      for row,a in cols.get(pr,[]):
       z=Q.add(out.get(row,Q.ZERO),Q.mul(a,value))
       if any(z):out[row]=z
       else:out.pop(row,None)
  return tuple(sorted(out.items()))
 def statistics(self):
  return dict(RowSlotsBeforeMask=self.row_slots,RowSlotsRetained=self.retained_row_slots,
   SelectedComponentCacheHits=self.component_rows.cache_info().hits,
   SelectedComponentCacheMisses=self.component_rows.cache_info().misses)
