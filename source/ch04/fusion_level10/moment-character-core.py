"""Exact packed-weight characters, for inventory only (no SDP projection)."""
import datetime,gzip,hashlib,json,pickle,time
from collections import Counter,defaultdict
from itertools import product
from math import comb
from pathlib import Path
R=Path(__file__).resolve().parent
RADIX=128
def pack(w):return sum(x*RADIX**i for i,x in enumerate(w))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,data):
 p=R/name;p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data));t.replace(p)
CP=[(2,-1),(-1,2),(1,1)];COLOR=CP+[tuple(-x for x in w) for w in CP]+[(0,0)]*2
VECTOR=[(0,0,0,0)]
for i in range(4):
 for sign in (-2,2):
  w=[0]*4;w[i]=sign;VECTOR.append(tuple(w))
BOSON=Counter(pack(c+v) for c in COLOR for v in VECTOR)
FERMION=Counter(pack(c+v) for c in COLOR for v in product((-1,1),repeat=4))
ROOTS=[pack(c+(0,)*4) for c in CP]
for i in range(4):
 w=[0]*6;w[i+2]=2;ROOTS.append(pack(w))
 for j in range(i+1,4):
  for sign in (-2,2):
   w=[0]*6;w[i+2]=2;w[j+2]=sign;ROOTS.append(pack(w))
DEN={0:1}
for r in ROOTS:
 out=defaultdict(int,DEN)
 for w,n in DEN.items():out[w+r]-=n
 DEN={w:n for w,n in out.items() if n}
assert len(DEN)==2304 and sum(BOSON.values())==72 and sum(FERMION.values())==128
# All physical grades used below have at most ten leaves; each coordinate
# is within [-20,20]. Radix 128 is therefore an injective additive encoding
# on this domain (including comparisons to Weyl-denominator shifts).
def extend(series,weights,exterior=False):
 d=len(series);out=defaultdict(int)
 for k in range(1,d+1):
  shifts=[(k*w,n*(-1 if exterior and k%2==0 else 1)) for w,n in weights.items()]
  for w,n in series[d-k].items():
   for v,m in shifts:out[w+v]+=n*m
 assert all(n%d==0 for n in out.values())
 char={w:n//d for w,n in out.items() if n};assert all(n>0 for n in char.values());return char
def singlets(char):
 n=sum(m*char.get(w,0) for w,m in DEN.items());assert n>=0;return n
def write_char(path,char):
 p=R/path;p.parent.mkdir(exist_ok=True);t=p.with_name(p.name+'.tmp')
 with gzip.open(t,'wb',compresslevel=1) as f:pickle.dump(char,f,protocol=4)
 t.replace(p);return sha(p)
