"""Keep auxiliary/Gram-null parameters separate from released formal columns."""

AUX_START=6654
AUX_DIM=131

def split_raw(row,A):
 physical={};nuisance={}
 for j,q in row.items():
  if q==A.ZERO:continue
  if j<AUX_START:physical[j]=q
  else:
   assert AUX_START<=j<AUX_START+AUX_DIM,'Unknown auxiliary raw coordinate'
   nuisance[j-AUX_START-AUX_DIM]=q  # -131..-1 before adding the two null actions
 return physical,{j-2:q for j,q in nuisance.items()}

def attach_actions(row,nuisance,actions,A):
 assert all(j>=0 for j in row) and all(j<=-3 for j in nuisance)
 assert len(actions)==2
 out=dict(row);A.axpy(out,nuisance,A.ONE)
 for j,q in zip([-2,-1],actions):
  if q!=A.ZERO:out[j]=q
 return out

def physical_consequences(reduced):
 """Nuisance columns sort first, so nonnegative pivot rows eliminate them."""
 physical=[];nuisance=[]
 for row in reduced:
  if not row:continue
  if min(row)<0:nuisance.append(row)
  else:
   assert all(j>=0 for j in row)
   physical.append(row)
 return physical,nuisance
