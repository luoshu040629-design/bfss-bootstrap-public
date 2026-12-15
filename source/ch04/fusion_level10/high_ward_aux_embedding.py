"""Physical Hermitian functions on an adjoint-closed coefficient slice."""
def hermitian_values(direct,adjoint_preimages,indices,Q):
 """Return [Re(F0),Im(F0),...] without conjugating a moment coordinate.

 Each entry of adjoint_preimages is (input_index, physical_dagger_phase).
 The phase belongs to the input monomial, whose dagger is the output.
 Hermitian polynomials need not have real monomial coefficients.
 """
 half=Q.F(1,2);minus_i_half=(Q.F(0),Q.F(0),-half,Q.F(0))
 result=[]
 for i in indices:
  before,phase=adjoint_preimages[i];row=[]
  for function in direct:
   z=function.get(i,Q.ZERO);dagger=Q.mul(phase,Q.conj(function.get(before,Q.ZERO)))
   row.extend([Q.scale(Q.add(z,dagger),half),Q.mul(Q.add(z,Q.neg(dagger)),minus_i_half)])
  result.append(row)
 return result
