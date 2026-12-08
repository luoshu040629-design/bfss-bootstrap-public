"""Finite Gram-entry coordinates and SU(2)-style strictness diagnostic.

All coordinate changes are over Q(sqrt(2)). The physical cone is unchanged.
Trace caps belong only to the diagnostic, never to an unrestricted bound.
"""
import gzip,hashlib,json,os,time
from pathlib import Path
from flint import fmpq
import safe_sdp_common as C
from safe_sdp_common import Z,ONE,Z4,q2,add,neg,mul,inv,conj,mul4,phase,ser
R,D,F,H,S=C.R,C.D,C.F,C.H,C.S
U=F/'finite-form-strictness-v2'
N=6654
def read(p):return json.loads(p.read_text())
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as s:
  for z in iter(lambda:s.read(4*1024*1024),b''):h.update(z)
 return h.hexdigest()
def save(p,d):
 p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.%d.tmp'%os.getpid());t.write_text(json.dumps(d,indent=2));os.replace(str(t),str(p))
def dumpgz(p,d):
 t=p.with_name(p.name+'.%d.tmp'%os.getpid())
 with gzip.open(t,'wt',compresslevel=1) as s:json.dump(d,s,separators=(',',':'))
 os.replace(str(t),str(p))
def accumulate(row,j,q):
 v=add(row.get(j,Z),q)
 if v==Z:row.pop(j,None)
 else:row[j]=v
def primes():
 import math
 out=[];p=1000033
 while len(out)<2:
  if all(p%d for d in range(3,math.isqrt(p)+1,2)):
   s=next(k for k in range(2,p) if k*k%p==2);out.append((p,s))
  p+=8
 return out
def forms(p):
 with gzip.open(p,'rt') as s:d=json.load(s)
 return [(row['Label'],{j:q2(q) for j,q in row['Entries']}) for row in d['Forms']]
