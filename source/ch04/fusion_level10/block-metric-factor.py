"""Exact diagonal-conjugated Kronecker inverse for block Gram metrics."""
import importlib.util
from pathlib import Path
R=Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('G',R/'block-q4-gauge.py');G=importlib.util.module_from_spec(s);s.loader.exec_module(G)
Q=G.fmpq;M=G.fmpq_mat
def eye(n):
 a=M(n,n)
 for i in range(n):a[i,i]=1
 return a
def multiply_class(a,b):
 ip=a//2+b//2;rp=a%2+b%2
 return 2*(ip%2)+rp%2,Q((-1)**(ip//2)*2**(rp//2))
def separable_scale(labels,r,s):
 if not all(labels[u*s+v]==(labels[u*s]^labels[v]^labels[0]) for u in range(r) for v in range(s)):return [Q(1)]*(r*s)
 out=[]
 for u in range(r):
  for v in range(s):
   cls,coef=multiply_class(labels[u*s],labels[v])
   for k in [labels[0],labels[u*s+v]]:
    cls,f=multiply_class(cls,k);coef*=f*Q(-1 if k>=2 else 1,2 if k%2 else 1)
   assert cls==0 and coef;out.append(coef)
 return out
def factor(d,r,s,labels):
 assert d.nrows()==d.ncols()==r*s and len(labels)==r*s
 scale=separable_scale(labels,r,s)
 a=M([[scale[u*s]*d[u*s,v*s]*scale[v*s] for v in range(r)] for u in range(r)])
 assert a[0,0]
 b=M([[scale[u]*d[u,v]*scale[v]/a[0,0] for v in range(s)] for u in range(s)])
 exact=all(scale[u*s+v]*d[u*s+v,x*s+y]*scale[x*s+y]==a[u,x]*b[v,y] for u in range(r) for v in range(s) for x in range(r) for y in range(s))
 if not exact:return None
 ai=a.inv();bi=b.inv();assert a*ai==eye(r) and b*bi==eye(s)
 return dict(Rows=r,Columns=s,Scale=scale,A=a,B=b,AI=ai,BI=bi)
def apply_inverse(f,v):
 r=f['Rows'];s=f['Columns'];t=v.ncols();scale=f['Scale'];assert v.nrows()==r*s
 # D_sep=S D S=A tensor B, hence D^-1=S(A^-1 tensor B^-1)S.
 left=M([[scale[u*s+a]*v[u*s+a,c] for a in range(s) for c in range(t)] for u in range(r)])
 left=f['AI']*left;out=[]
 for u in range(r):
  piece=f['BI']*M([[left[u,a*t+c] for c in range(t)] for a in range(s)])
  out.extend([[scale[u*s+a]*piece[a,c] for c in range(t)] for a in range(s)])
 return M(out)
