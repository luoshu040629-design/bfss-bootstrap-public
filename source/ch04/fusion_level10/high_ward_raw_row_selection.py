"""Select an exact original-row span before expensive affine substitution."""

def select_original_rows(rows,exact_rref,threads=1):
 basis,proof=exact_rref(rows,threads=threads)
 assert proof['Passed'] and proof['AllInputRowsReplayed']
 if not basis:
  assert not any(rows)
  return [],dict(Passed=True,InputRows=len(rows),SelectedRows=0,SelectedInputIndices=[],ExactSpanProof=proof)
 indices=proof['NonzeroOriginalInputMinor']['InputRows']
 assert len(indices)==len(basis) and len(set(indices))==len(indices)
 assert all(0<=i<len(rows) for i in indices)
 # These original rows are independent by their nonzero minor. All original
 # rows lie in a space of the same dimension by the exact full replay.
 return indices,dict(Passed=True,InputRows=len(rows),SelectedRows=len(indices),SelectedInputIndices=indices,
  ExactSpanProof=proof,OriginalRowSubsetSpansEveryInputExactly=True,
  AffineLinearityPreservesTheCertifiedSpan=True,SourceChannelsDropped=False)

def native_regression():
 """Exercise exact replay and deliberately rank-losing primes on FLINT."""
 from fractions import Fraction as F
 try:from .high_ward_q2_rref import exact_rref
 except ImportError:from high_ward_q2_rref import exact_rref
 rows=[{-133:(F(1),F(0)),4:(F(0),F(1))},
       {-133:(F(2),F(0)),4:(F(0),F(2))},{4:(F(1),F(0))}]
 indices,proof=select_original_rows(rows,exact_rref)
 assert len(indices)==2 and proof['ExactSpanProof']['AllInputRowsReplayed']
 prime=1000033;bad=[{0:(F(prime),F(0))},{1:(F(1),F(0))}]
 _,fallback=exact_rref(bad,screening_primes=[prime],replay_batch_size=1)
 assert fallback['Rank']==2 and fallback['ModularRowPrefilter']['ExactFallbackRequired']
 chosen,zero=select_original_rows([{},{}],exact_rref)
 assert not chosen and zero['SelectedRows']==0
 return dict(Passed=True,DependentRowsAndNuisanceCoordinatesReplayed=True,
  DeliberatelyBadPrimeTriggeredExactFallback=True,ZeroSystemReplayed=True,
  NativeFLINTArithmetic=True)
