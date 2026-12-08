"""Exact recursive PBW symbol evaluator over Q(i,sqrt(2)), using FLINT.

Input fields are in the positive component gauge. No operator contact is
discarded: this module evaluates only explicitly labelled leading symbols.
"""
import hashlib,importlib.util,json,sys
from pathlib import Path
R=Path(__file__).resolve().parent;sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
from flint import fmpq,fmpq_mat
s=importlib.util.spec_from_file_location('Q',R/'exact-q4-v2.py');Q=importlib.util.module_from_spec(s);s.loader.exec_module(Q)
TABLE={}
for a in range(4):
 for b in range(4):
  ip=a//2+b//2;rp=a%2+b%2;TABLE[a,b]=(2*(ip%2)+rp%2,(-1)**(ip//2)*2**(rp//2))
def zero(m,n):return tuple(fmpq_mat(m,n) for _ in range(4))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def transpose(a):return tuple(x.transpose() for x in a)
def scale(a,z):
 out=list(zero(a[0].nrows(),a[0].ncols()))
 for i,x in enumerate(a):
  if not x:continue
  for j,v in enumerate(z):
   if v:
    c,k=TABLE[i,j];out[c]+=x*(fmpq(str(v))*k)
 return tuple(out)
def product(a,b):
 out=list(zero(a[0].nrows(),b[0].ncols()))
 for i,x in enumerate(a):
  if not x:continue
  for j,y in enumerate(b):
   if not y:continue
   c,k=TABLE[i,j];out[c]+=(x*y)*k
 return tuple(out)
def scalar(a,i,j):return tuple(x[i,j] for x in a)
def wedge_sign(left,right):return -1 if sum((left>>(bit+1)).bit_count() for bit in range(right.bit_length()) if right>>bit&1)%2 else 1
class ExactEvaluator:
 def __init__(self,points,dagger=False,report=None):
  self.points=points;self.dagger=dagger;self.report=report or (lambda **kw:None);self.data={};self.values={};self.vertices={};self.catalogs={};self.index={}
  for stem,result in [('rational-gauge-v2','rational-gauge-v2-result'),('virtual-psi4-rational','virtual-psi4-gauge-result')]:
   path=R/(stem+'-index.json');receipt=json.loads((R/(result+'.json')).read_text());assert receipt['Passed'] and hashlib.sha256(path.read_bytes()).hexdigest()==receipt['IndexSHA256']
   for x in json.loads(path.read_text())['Artifacts']:self.index[x['Path']]=x
 def load(self,kind,key):
  if (kind,key) in self.data:return self.data[kind,key]
  tail=('vertices' if kind=='vertex' else 'sectors')+'/'+key+'.json'
  name=next(n for n in ('rationalized-v2-'+tail,'rationalized-virtual-psi4-'+tail) if n in self.index)
  path=R/name;assert hashlib.sha256(path.read_bytes()).hexdigest()==self.index[name]['OutputSHA256']
  d=json.loads(path.read_text());assert d['ExactPositiveSquareRootReplay'] and d['CoefficientField']=='Q(i,sqrt(2))'
  self.data[kind,key]=d;self.catalogs[kind,key]=[Q.conj(Q.from_surd(c)) if self.dagger else Q.from_surd(c) for c in d['Catalog']];return d
 def vertex(self,key,mu):
  if (key,mu) in self.vertices:return self.vertices[key,mu]
  d=self.load('vertex',key);shape=d['Dimensions'];out=[list(zero(shape[0],shape[1])) for _ in range(shape[2])]
  for (i,j,k),v in d['Arrays'][str(mu)]['Entries']:
   for c,q in enumerate(self.catalogs['vertex',key][v-1]):
    if q:out[k-1][c][i-1,j-1]=fmpq(str(q))
  self.vertices[key,mu]=[tuple(x) for x in out];return self.vertices[key,mu]
 def combine(self,color,spin,previous,field):
  out=zero(color[0][0].nrows(),spin[0][0].nrows())
  for j,s in enumerate(spin):
   ce=zero(color[0][0].nrows(),color[0][0].ncols())
   for i,c in enumerate(color):
    z=scalar(field,i,j)
    if any(z):ce=add(ce,scale(c,z))
   if any(bool(x) for x in ce):out=add(out,product(product(ce,previous),transpose(s)))
  return out
 def evaluate(self,key):
  if key in self.values:return self.values[key]
  d=self.load('sector',key)
  if d['BaseField'] is not None:out=[self.points[d['BaseField']]]
  else:
   grade=d['Grade'];field=self.points['psi' if grade[2] else 'P' if grade[1] else 'X'];out=[{} for _ in range(d['PBWRows'])]
   for rec in d['Records']:
    prev=self.evaluate(rec['PrefixSectorID']);cc=self.vertex(rec['ColorVertexID'],rec['ColorMultiplicity']);ss=self.vertex(rec['SpinVertexID'],rec['SpinMultiplicity'])
    entries={(i-1,j-1):self.catalogs['sector',key][v-1] for (i,j),v in d['Arrays'][rec['CoefficientArray']]['Entries']}
    for j in sorted({j for i,j in entries}):
     coupled={}
     for left,u in prev[j].items():
      for right,z in field.items():
       if left&right:continue
       v=self.combine(cc,ss,u,z);sign=wedge_sign(left,right)
       if sign<0:v=tuple(-x for x in v)
       mask=left|right;coupled[mask]=add(coupled.get(mask,zero(v[0].nrows(),v[0].ncols())),v)
     for (i,jj),coef in entries.items():
      if jj!=j:continue
      for mask,v in coupled.items():out[i][mask]=add(out[i].get(mask,zero(v[0].nrows(),v[0].ncols())),scale(v,coef))
  self.values[key]=out;self.report(Sector=key,Grade=d['Grade'],Rows=len(out),CachedSectors=len(self.values));return out
