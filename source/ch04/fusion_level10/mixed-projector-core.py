"""Exact single-species exchange projection, without full rational RREF."""
import hashlib,json,os,sys,time
from pathlib import Path
R=Path(__file__).resolve().parent;sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
from flint import fmpq,fmpq_mat
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,d):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.%d.tmp'%os.getpid());t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def matrix_json(a):return dict(Shape=[a.nrows(),a.ncols()],Values=[[str(a[i,j]) for j in range(a.ncols())] for i in range(a.nrows())])
def matrix(d):
 a=fmpq_mat([[fmpq(x) for x in row] for row in d['Values']]);assert [a.nrows(),a.ncols()]==d['Shape'];return a
def write_matrix(path,a):
 save(path,matrix_json(a));save(path.with_suffix('.receipt.json'),dict(Passed=True,SHA256=sha(path)))
def read_matrix(path):
 rec=json.loads(path.with_suffix('.receipt.json').read_text());assert rec['Passed'] and sha(path)==rec['SHA256'];return matrix(json.loads(path.read_text()))
def prepare(name):
 receipt=json.loads((R/(name+'-assembly-result.json')).read_text());path=R/(name+'-matrices.json');assert receipt['Passed'] and sha(path)==receipt['MatrixSHA256'];src=json.loads(path.read_text())
 assert sha(R/(name+'-matrices.wxf'))==src['OriginalWXFSHA256'];assert len(src['Fields'])==1
 n=src['Coordinates'];m=src['ExpectedMoments'];field=src['Fields'][0];fieldindex={'X':0,'P':1,'psi':2}[field];r=src['LeftGrade'][fieldindex];s=src['RightGrade'][fieldindex];assert r>0 and s>0
 parent=list(range(n));weight=[0]*n
 def find(x):
  if parent[x]!=x:
   root,z=find(parent[x]);weight[x]^=z;parent[x]=root
  return parent[x],weight[x]
 for p in [src['Metric'],src['Equations'][field]]:
  assert p['Passed'] and p['ExactCoefficientReplay'] and p['IndexBase']==1 and p['Shape']==[n,n]
  for (i,j),k in zip(p['Positions'],p['ValueIndices']):
   ri,wi=find(i-1);rj,wj=find(j-1);c=p['Catalog'][k-1][0]
   if ri==rj:assert wi^wj==c
   else:parent[rj]=ri;weight[rj]=wi^wj^c
 labels=[find(i)[1] for i in range(n)]
 def rational(p):
  for (i,j),k in zip(p['Positions'],p['ValueIndices']):
   a=labels[i-1];b=labels[j-1];c,num,den=p['Catalog'][k-1];ip=a//2+b//2+c//2;rp=a%2+b%2+c%2
   assert ip%2==rp%2==0
   factor=(-1)**(a//2+ip//2)*2**(rp//2)
   yield i-1,j-1,fmpq(int(num)*factor,int(den))
 plan=json.loads((R/'gram-contraction-plan.json').read_text());groups=[];lookup={};start=0
 for b in plan['Blocks']:
  na=sum(x['Grade']==src['LeftGrade'] for x in b['Rows']);nb=sum(x['Grade']==src['RightGrade'] for x in b['Rows']);size=na*nb
  if not size:continue
  k=len(groups);groups.append(dict(Block=b['ID'],Start=start,Size=size))
  for i in range(start,start+size):lookup[i]=k
  start+=size
 assert start==n
 D=[fmpq_mat(g['Size'],g['Size']) for g in groups];H=[fmpq_mat(g['Size'],n) for g in groups]
 for i,j,v in rational(src['Metric']):
  k=lookup[i];assert lookup[j]==k;D[k][i-groups[k]['Start'],j-groups[k]['Start']]=v
 for i,j,v in rational(src['Equations'][field]):k=lookup[i];H[k][i-groups[k]['Start'],j]=v
 inverses=[]
 for d in D:
  inv=d.inv();eye=fmpq_mat(d.nrows(),d.nrows())
  for i in range(d.nrows()):eye[i,i]=1
  assert d*inv==eye;inverses.append(inv)
 metadata=dict(Name=name,Coordinates=n,ExpectedMoments=m,Fields=src['Fields'],LeftDegree=r,RightDegree=s,PolynomialDegree=min(r,s),DiagonalClasses=labels,Groups=groups,SourceMatrixSHA256=sha(path),OriginalWXFSHA256=src['OriginalWXFSHA256'])
 return metadata,D,inverses,H
def polynomial(v,Dinv,H,r,s):
 # Q=I-D^-1 H; each factor is I-r*s/[j*(r+s+1-j)] D^-1 H.
 for j in range(1,min(r,s)+1):v=v-fmpq(r*s,j*(r+s+1-j))*(Dinv*(H*v))
 return v
