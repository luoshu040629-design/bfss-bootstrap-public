"""One exact affine substitution for a batch; released directions stay free."""
def substitute(original,back,free,released,gauges,A):
 out={}
 for j,c in original.items():
  if j in back:A.axpy(out,back[j],c)
  else:
   assert j in free
   value=A.add(out.get(j,A.ZERO),c)
   if value!=A.ZERO:out[j]=value
   else:out.pop(j,None)
 def dot(vector):
  value=A.ZERO
  for j,q in vector.items():
   if j in original:value=A.add(value,A.mul(original[j],q))
  return value
 for k,vector in enumerate(released):
  value=dot(vector)
  if value!=A.ZERO:out[6654+k]=value
 return out,[dot(vector) for vector in gauges]

def reduce_rows(row,basis,A):
 row=dict(row)
 for old in basis:
  pivot=min(old);factor=row.get(pivot,A.ZERO)
  if factor!=A.ZERO:A.axpy(row,old,(-factor[0],-factor[1]))
 return row
