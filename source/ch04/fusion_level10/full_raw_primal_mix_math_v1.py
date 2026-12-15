"""Exact affine mixing; PSD decisions remain interval certificates, never clips."""
from high_ward_dual_repair_math_v1 import add,mul,scale

def evaluate_two_grams(entries,candidate,anchor,row_powers,Q,Matrix,batch_rows=32):
 assert len(candidate)==len(anchor)
 F=Q.F;n=len(row_powers);vectors=[[(F(1),F(0))]+[Q.parse(v) for v in x] for x in [candidate,anchor]]
 values=Matrix(len(vectors[0]),4)
 for k in range(len(vectors[0])):
  for j in range(2):values[k,2*j]=vectors[j][k][0];values[k,2*j+1]=vectors[j][k][1]
 grams=[[[Q.ZERO]*n for _ in range(n)] for j in range(2)];batch=[];seen=set();checks=0
 def flush():
  nonlocal checks
  ma=Matrix(len(batch),len(vectors[0]));mb=Matrix(len(batch),len(vectors[0]))
  for r,(i,j,row) in enumerate(batch):
   keys=set()
   for k,raw in row:
    assert 0<=k<len(vectors[0]) and k not in keys;keys.add(k);ma[r,k],mb[r,k]=Q.parse(raw)
  av=ma*values;bv=mb*values
  for r,(i,j,row) in enumerate(batch):
   for vector in range(2):
    q=(av[r,2*vector]+2*bv[r,2*vector+1],av[r,2*vector+1]+bv[r,2*vector])
    if checks<4:
     expected=Q.ZERO
     for k,raw in row:expected=add(expected,mul(Q.parse(raw),vectors[vector][k]))
     assert q==expected;checks+=1
    grams[vector][i][j]=grams[vector][j][i]=scale(q,F(2)**(row_powers[i]+row_powers[j]))
  batch.clear()
 for i,j,row in entries:
  assert 0<=i<=j<n and (i,j) not in seen;seen.add((i,j));batch.append((i,j,row))
  if len(batch)==batch_rows:flush()
 if batch:flush()
 return grams

def mix_matrix(candidate,anchor,t,Q):
 F=Q.F;t=F(t);assert 0<=t<=1
 assert len(candidate)==len(anchor) and all(len(row)==len(candidate) for row in candidate+anchor)
 return [[add(scale(c,1-t),scale(a,t)) for c,a in zip(crow,arow)] for crow,arow in zip(candidate,anchor)]

def recover_block(candidate,anchor,Q,psd,refinements=3):
 """Return a proven feasible t; t=1 reuses the supplied strict anchor proof."""
 F=Q.F;failed=F(0);history=[];feasible=None;certificate=None
 for exponent in [1,2,4,8,16,32,64,128,256,512,1024]:
  t=1-F(2)**(-exponent);report=psd(mix_matrix(candidate,anchor,t,Q),Q);history.append(dict(T=str(t),PSD=report))
  if report.get('PositiveSemidefiniteCertified'):feasible=t;certificate=report;break
  failed=t
 if feasible is None:return dict(T='1',AnchorProofReused=True,History=history,NontrivialRecovery=False)
 for _ in range(refinements):
  t=(failed+feasible)/2;report=psd(mix_matrix(candidate,anchor,t,Q),Q);history.append(dict(T=str(t),PSD=report))
  if report.get('PositiveSemidefiniteCertified'):feasible=t;certificate=report
  else:failed=t
 return dict(T=str(feasible),AnchorProofReused=False,PSD=certificate,History=history,NontrivialRecovery=True)

def common_mix_weights(local_t,F):
 values=[F(t) for t in local_t];assert values and all(0<=v<=1 for v in values);common=max(values)
 coefficients=[]
 for value in values:
  a=F(0) if value==1 else (common-value)/(1-value)
  assert 0<=a<=1 and (1-a)*value+a==common;coefficients.append(a)
 return common,coefficients
