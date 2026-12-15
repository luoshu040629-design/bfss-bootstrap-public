"""Exact rectangular dual lift and original-pencil replay over Q(sqrt(2)).

Reduced native X is checked in its own dimension. It never substitutes for
the original physical Gram matrix. Constant identity padding has physical Z=0.
"""
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def scale(a,t):return a[0]*t,a[1]*t
def neg(a):return -a[0],-a[1]
def pairing(a,b,F):
 assert len(a)==len(b);out=(F(0),F(0));n=len(a)
 for i in range(n):
  assert len(a[i])==len(b[i])==n
  for j in range(i,n):out=add(out,scale(mul(a[i][j],b[i][j]),1 if i==j else 2))
 return out
def scaled_kernel_rows(kernel,powers,F):
 n=kernel['OriginalOrder'];m=kernel['DualKernelOrder'];rows=[[] for _ in range(n)]
 if kernel['Identity']:
  assert n==m==len(powers)
  for i in range(n):rows[i]=[(i,(F(2)**powers[i],F(0)))]
 else:
  assert m==len(powers) or not m
  for i,j,pair in kernel['SparseKernel']:rows[i].append((j,tuple(F(v)*F(2)**powers[j] for v in pair)))
 return rows
def lift_dual(y,kernel,powers,F):
 n=kernel['OriginalOrder'];m=kernel['DualKernelOrder'];zero=(F(0),F(0))
 if not m:return [[zero]*n for _ in range(n)]
 assert len(y)==m and all(len(row)==m for row in y);rows=scaled_kernel_rows(kernel,powers,F);left=[]
 for row in rows:
  values=[zero]*m
  for i,q in row:
   for j in range(m):values[j]=add(values[j],mul(q,y[i][j]))
  left.append(values)
 result=[[zero]*n for _ in range(n)]
 for i in range(n):
  for j in range(i,n):
   value=zero
   for k,q in rows[j]:value=add(value,mul(left[i][k],q))
   result[i][j]=result[j][i]=value
 return result
def project_gram(g,kernel,powers,F):
 n=kernel['OriginalOrder'];m=kernel['DualKernelOrder'];zero=(F(0),F(0));assert len(g)==n
 if not m:return [[(F(1),F(0))]]
 rows=scaled_kernel_rows(kernel,powers,F);columns=[[] for _ in range(m)]
 for i,row in enumerate(rows):
  for j,q in row:columns[j].append((i,q))
 left=[[zero]*m for _ in range(n)]
 for i in range(n):
  for j,column in enumerate(columns):
   value=zero
   for k,q in column:value=add(value,mul(g[i][k],q))
   left[i][j]=value
 result=[[zero]*m for _ in range(m)]
 for i,column in enumerate(columns):
  for j in range(i,m):
   value=zero
   for k,q in column:value=add(value,mul(q,left[k][j]))
   result[i][j]=result[j][i]=value
 return result
def restore_gram_q(native,old_null,F):
 assert len(native)==486 and set(old_null)=={'486','488'};mapping=list(range(1,486))+[487];old=[(F(0),F(0))]*488
 for k,value in zip(mapping,native):old[k-1]=value if isinstance(value,tuple) else (F(value),F(0))
 for k,pair in old_null.items():old[int(k)-1]=tuple(F(v) for v in pair)
 return old

def restore_raw_q(chart,native,old_null,F,Matrix):
 from high_ward_gram_entry_chart_v1 import backward
 old=restore_gram_q(native,old_null,F);scaled=[scale(q,F(2)**p) for q,p in zip(old,chart['EntryPowersTwo'])];restored=backward(chart,scaled,F,Matrix)
 return [add(q,tuple(F(v) for v in a)) for q,a in zip(restored,chart['AnchorOriginalQ'])]

def replay_original(entries,q,z,n,F,Matrix,batch_rows=32):
 """Return full original G, exact A*Z, and -<G0,Z>, without a dummy X."""
 zero=(F(0),F(0));assert len(q)==488 and len(z)==n;v=Matrix(489,2);v[0,0]=1
 for k,(a,b) in enumerate(q,1):v[k,0]=a;v[k,1]=b
 gram=[[zero]*n for _ in range(n)];derivatives=[zero]*488;constant=zero;batch=[];seen=set();count=0
 def flush():
  nonlocal constant,count
  if not batch:return
  ma=Matrix(len(batch),489);mb=Matrix(len(batch),489);wa=Matrix(1,len(batch));wb=Matrix(1,len(batch))
  for r,(i,j,row) in enumerate(batch):
   weight=1 if i==j else 2;wa[0,r]=z[i][j][0]*weight;wb[0,r]=z[i][j][1]*weight;keys=set()
   for k,pair in row:
    assert 0<=k<=488 and k not in keys;keys.add(k);ma[r,k]=F(pair[0]);mb[r,k]=F(pair[1]);count+=1
  av=ma*v;bv=mb*v;da=wa*ma+2*(wb*mb);db=wa*mb+wb*ma
  for r,(i,j,row) in enumerate(batch):gram[i][j]=gram[j][i]=(av[r,0]+2*bv[r,1],av[r,1]+bv[r,0])
  constant=add(constant,(da[0,0],db[0,0]))
  for k in range(488):derivatives[k]=add(derivatives[k],(da[0,k+1],db[0,k+1]))
  batch.clear()
 for i,j,row in entries:
  assert 0<=i<=j<n and (i,j) not in seen;seen.add((i,j));batch.append((i,j,row))
  if len(batch)==batch_rows:flush()
 flush();return dict(OriginalGram=gram,OriginalDerivativeContractions=derivatives,NegativeOriginalConstantPairing=neg(constant),OriginalMomentComplementarity=pairing(gram,z,F),ExactOriginalCoefficientRecords=count)
def block_identities(g,z,x,y,kernel,powers,F):
 projected=project_gram(g,kernel,powers,F);native=pairing(x,y,F);physical=pairing(g,z,F);projectedpair=pairing(projected,y,F);padding=pairing(projected,y,F) if not kernel['DualKernelOrder'] else (F(0),F(0))
 assert physical==add(projectedpair,neg(padding)),'Exact rectangular lift pairing failed'
 difference=[[add(a,neg(b)) for a,b in zip(row,xx)] for row,xx in zip(projected,x)];error=pairing(difference,y,F);assert physical==add(add(native,error),neg(padding))
 return dict(NativeComplementarity=native,OriginalMomentComplementarity=physical,ProjectedPrimalLinearErrorTerm=error,ComputationalIdentityPaddingPairing=padding,ExactRectangularLiftPairingPassed=True)
