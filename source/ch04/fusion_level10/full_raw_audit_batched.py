"""Native exact matrix/vector replay of the immutable original pencils."""
from full_raw_original_audit_math import scaled_variables,matrix_congruence,finalize_replay
def replay(entries,scaled_x,scaled_X,scaled_Y,variable_powers,row_powers,Q,matrix_factory=None,batch_rows=32):
 if matrix_factory is None:
  from flint import fmpq_mat
  matrix_factory=fmpq_mat
 F=Q.F;n=len(row_powers);x=scaled_variables(scaled_x,variable_powers,F);values=[F(1)]+x
 Z=matrix_congruence(scaled_Y,row_powers,F);gram=[[Q.ZERO]*n for _ in range(n)];derivatives=[Q.ZERO for _ in x]
 constant=Q.ZERO;count=0;checks=0;seen=set();batch=[]
 def flush():
  nonlocal constant,count,checks
  ma=matrix_factory(len(batch),len(values));mb=matrix_factory(len(batch),len(values));v=matrix_factory(len(values),1);w=matrix_factory(1,len(batch))
  for k,value in enumerate(values):v[k,0]=value
  for r,(i,j,row) in enumerate(batch):
   w[0,r]=Z[i][j]*(1 if i==j else 2);keys=set()
   for k,raw in row:
    assert 0<=k<len(values) and k not in keys;keys.add(k);a,b=Q.parse(raw);ma[r,k]=a;mb[r,k]=b;count+=1
  ga=ma*v;gb=mb*v;da=w*ma;db=w*mb
  for r,(i,j,row) in enumerate(batch):
   q=(ga[r,0],gb[r,0]);gram[i][j]=gram[j][i]=q
   if checks<2:
    expected=Q.ZERO
    for k,raw in row:expected=Q.add(expected,Q.scale(Q.parse(raw),values[k]))
    assert q==expected;checks+=1
  constant=Q.add(constant,(da[0,0],db[0,0]))
  for k in range(len(x)):derivatives[k]=Q.add(derivatives[k],(da[0,k+1],db[0,k+1]))
  batch.clear()
 for i,j,row in entries:
  assert 0<=i<=j<n and (i,j) not in seen;seen.add((i,j));batch.append((i,j,row))
  if len(batch)==batch_rows:flush()
 if batch:flush()
 result=finalize_replay(gram,derivatives,constant,scaled_x,scaled_X,scaled_Y,variable_powers,row_powers,Q,count)
 result['NativeBatchReferenceChecks']=checks;return result
