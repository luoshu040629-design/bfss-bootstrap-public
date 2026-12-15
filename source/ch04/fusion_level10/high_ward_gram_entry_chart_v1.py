"""An invertible Gram-entry chart over Q(sqrt(2)); no cone is removed."""
from high_ward_q2_gauged_solve import gauges

def build(support,F,Matrix):
 n=len(support);rows=[]
 for item in support:
  factor=1 if item['I']==item['J'] else 2
  rows.append({k-1:(F(q[0])*factor,F(q[1])*factor) for k,q in item['Coefficients'] if k})
 gauge=gauges(rows,list(range(n)))
 if gauge is None:raise ValueError('This support has no exact rational radical gauge')
 rp,cp=gauge;r=Matrix(n,n)
 for i,row in enumerate(rows):
  for j,(a,b) in row.items():
   if a:assert not b and rp[i]==cp[j];r[i,j]=a
   else:assert rp[i]!=cp[j];r[i,j]=b*(2 if cp[j] else 1)
 identity=Matrix(n,n)
 for i in range(n):identity[i,i]=1
 inv=r.solve(identity,algorithm='dixon')
 assert r*inv==identity and inv*r==identity
 return dict(RationalMatrix=r,RationalInverse=inv,RowRadicalPowers=rp,ColumnRadicalPowers=cp,Rows=rows)

def radical(a,b,power,F):
 if power==0:return a,b
 if power==1:return 2*b,a
 if power==-1:return b,a/2
 raise ValueError(power)

def product(matrix,values,F,Matrix):
 n=len(values);left=Matrix(n,2)
 for i,(a,b) in enumerate(values):left[i,0]=a;left[i,1]=b
 out=matrix*left
 return [(out[i,0],out[i,1]) for i in range(out.nrows())]

def forward(chart,values,F,Matrix):
 cp=chart['ColumnRadicalPowers'];rp=chart['RowRadicalPowers']
 gauged=[radical(a,b,-p,F) for (a,b),p in zip(values,cp)]
 out=product(chart['RationalMatrix'],gauged,F,Matrix)
 return [radical(a,b,p,F) for (a,b),p in zip(out,rp)]

def backward(chart,values,F,Matrix):
 rp=chart['RowRadicalPowers'];cp=chart['ColumnRadicalPowers']
 gauged=[radical(a,b,-p,F) for (a,b),p in zip(values,rp)]
 out=product(chart['RationalInverse'],gauged,F,Matrix)
 return [radical(a,b,p,F) for (a,b),p in zip(out,cp)]

def inverse_transpose(chart,values,F,Matrix):
 # B = D_r R D_c^-1; B^-T = D_r^-1 R^-T D_c.
 rp=chart['RowRadicalPowers'];cp=chart['ColumnRadicalPowers']
 gauged=[radical(a,b,p,F) for (a,b),p in zip(values,cp)]
 out=product(chart['RationalInverse'].transpose(),gauged,F,Matrix)
 return [radical(a,b,-p,F) for (a,b),p in zip(out,rp)]

def transform_rows(chart,rows,anchor,powers,F,Matrix):
 """Batch affine entry rows through the exact inverse, including the anchor shift.

 Rows are sparse dictionaries {0:constant,1..n:derivatives}, with Q(sqrt2)
 values. Every derivative batch is also replayed through the original B.
 """
 n=len(anchor);assert len(powers)==n and len(chart['RowRadicalPowers'])==n
 cp=chart['ColumnRadicalPowers'];rp=chart['RowRadicalPowers'];left=Matrix(2*len(rows),n);constants=[]
 for r,row in enumerate(rows):
  c=row.get(0,(F(0),F(0)))
  for k,(a,b) in row.items():
   if not k:continue
   assert 1<=k<=n
   x,y=anchor[k-1];c=(c[0]+a*x+2*b*y,c[1]+a*y+b*x)
   u,v=radical(a,b,cp[k-1],F);left[2*r,k-1]=u;left[2*r+1,k-1]=v
  constants.append(c)
 out=left*chart['RationalInverse']
 assert out*chart['RationalMatrix']==left,'Exact full derivative inverse replay'
 results=[]
 for r,c in enumerate(constants):
  row={0:c} if any(c) else {}
  for k in range(n):
   a,b=radical(out[2*r,k],out[2*r+1,k],-rp[k],F);factor=F(2)**powers[k];q=(a*factor,b*factor)
   if any(q):row[k+1]=q
  results.append(row)
 return results

def dyadic_upper_power(value,F):
 a,b=value;bound=abs(a)+2*abs(b)
 if not bound:return 0
 numerator=int(bound.p);denominator=int(bound.q)
 power=numerator.bit_length()-denominator.bit_length()
 if F(2)**power<bound:power+=1
 assert F(2)**power>=bound and F(2)**(power-1)<bound
 return power
