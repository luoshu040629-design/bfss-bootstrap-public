"""Exclusive nested wall timers; child time is never counted twice."""
import time
from contextlib import contextmanager
class TimingLedger:
 def __init__(self,clock=time.perf_counter):self.clock=clock;self.totals={};self.calls={};self.stack=[];self.last=clock()
 def accrue(self):
  now=self.clock()
  if self.stack:
   key=self.stack[-1];self.totals[key]=self.totals.get(key,0.)+now-self.last
  self.last=now
 @contextmanager
 def scope(self,key):
  self.accrue();self.stack.append(key);self.calls[key]=self.calls.get(key,0)+1
  try:yield
  finally:self.accrue();assert self.stack.pop()==key
 def snapshot(self):
  self.accrue();total=sum(self.totals.values())
  return dict(Seconds=dict(self.totals),Calls=dict(self.calls),MeasuredSeconds=total,ExclusivePercent={k:100*v/total if total else 0 for k,v in self.totals.items()})
