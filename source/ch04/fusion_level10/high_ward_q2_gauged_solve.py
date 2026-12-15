"""Exact radical gauges for Q(sqrt(2)) square systems; original replay required."""
def gauges(rows,columns):
 n=len(columns);cp={j:i for i,j in enumerate(columns)};parent=list(range(2*n));parity=[0]*(2*n)
 def find(i):
  if parent[i]!=i:
   root,p=find(parent[i]);parity[i]^=p;parent[i]=root
  return parent[i],parity[i]
 for i,row in enumerate(rows):
  for j,(a,b) in row.items():
   if j not in cp or not(a or b):continue
   if a and b:return None
   r,x=find(i);c,y=find(n+cp[j]);needed=int(bool(b))
   if r==c:
    if x^y!=needed:return None
   else:parent[c]=r;parity[c]=x^y^needed
 return [find(i)[1] for i in range(n)],[find(n+i)[1] for i in range(n)]

def solve_block(left,right,rows,columns,progress,block):
 from flint import fmpq_mat,fmpq
 import time
 n=len(columns);width=right.ncols();g=gauges(rows,columns)
 if g is None:
  if n>=1000:raise GaugeNotAvailable('No exact radical gauge for this large block')
  value=left.solve(right,algorithm='dixon');return value,dict(Backend='faithful-rational-Dixon',OriginalOrder=n,RationalSolveOrder=2*n)
 rp,cp=g;position={j:i for i,j in enumerate(columns)};rational=fmpq_mat(n,n);rhs=fmpq_mat(n,2*width)
 for i,row in enumerate(rows):
  for j,(a,b) in row.items():
   if j not in position:continue
   k=position[j]
   if a:
    assert not b and rp[i]==cp[k];value=a
   else:
    assert b and rp[i]!=cp[k];value=b*(2 if cp[k] else 1)
   rational[i,k]=fmpq(str(value))
 for i in range(n):
  for k in range(width):
   a=right[2*i,k];b=right[2*i+1,k]
   rhs[i,2*k]=b if rp[i] else a;rhs[i,2*k+1]=a/2 if rp[i] else b
 progress('exact-radical-gauged-Dixon-block',Block=block,BlockOrder=n,NativeRationalOrder=n,FaithfulRationalOrderAvoided=2*n,FreeColumns=width)
 start=time.monotonic();solution=rational.solve(rhs,algorithm='dixon');solved=time.monotonic()
 assert rational*solution==rhs,'Exact rational gauge solve residual'
 out=fmpq_mat(2*n,width)
 for i in range(n):
  for k in range(width):
   a=solution[i,2*k];b=solution[i,2*k+1]
   out[2*i,k]=2*b if cp[i] else a;out[2*i+1,k]=a if cp[i] else b
 # The caller also checks left*out=right in the original faithful field.
 return out,dict(Backend='exact-radical-gauged-rational-Dixon',OriginalOrder=n,RationalSolveOrder=n,
  AvoidedFaithfulOrder=2*n,RowSqrt2Powers=rp,ColumnSqrt2Powers=cp,ExactRationalResidualReplayed=True,SolveSeconds=solved-start)

class GaugeNotAvailable(RuntimeError):pass
