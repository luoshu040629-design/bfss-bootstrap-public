"""Small native-FLINT regression required before enabling screened batches."""
try:
 from .high_ward_native_q4 import NativeQ4
 from .high_ward_screened_projection import project_batch_screened
except ImportError:
 from high_ward_native_q4 import NativeQ4
 from high_ward_screened_projection import project_batch_screened


def regression():
 Q=NativeQ4();a=Q.parse(['1/3','2/5','3/7','4/11']);b=Q.parse(['-2','1','-1/2','1/13'])
 def product(matrix,column):
  out=[]
  for row in matrix:
   value=Q.ZERO
   for x,y in zip(row,column):value=Q.add(value,Q.mul(x,y))
   out.append(value)
  return out
 matrix=[[Q.ONE,a],[b,Q.parse(['3','-1','1','1'])]]
 cases=[('mixed-four-part-dependencies',matrix,[[Q.ONE,Q.ZERO],[Q.ZERO,Q.ONE],[a,b],[Q.ZERO,Q.ZERO],[b,a]],None,2),
  ('bad-prime-rank-loss',[[Q.ONE,Q.ZERO],[Q.ZERO,Q.ONE]],[[Q.ONE,Q.ZERO],[Q.ONE,Q.scale(Q.ONE,17)]],
   [17,41,73,89,97,113,137,193,233,241],2),
  ('bad-prime-zero-rank',[[Q.ONE]],[[Q.scale(Q.ONE,17)],[Q.scale(Q.ONE,34)]],
   [17,41,73,89,97,113,137,193,233,241],2),
  ('exact-zero-rank',[[Q.ONE]],[[Q.ZERO],[Q.ZERO]],None,0)]
 proofs=[]
 for name,matrix,solutions,primes,expected_columns in cases:
  rhs=[product(matrix,column) for column in solutions];calls=[0]
  def exact():calls[0]+=1;return [rhs]
  def provider(field):return [[[field.parse(q) for q in column] for column in rhs]]
  actual,proof=project_batch_screened([matrix],provider,exact,Q,prime_iterator=primes)
  assert actual==[solutions] and calls==[1] and proof['AllOriginalColumnsExactlyCertified']
  assert proof['CRTColumnsPerTarget']==expected_columns
  if name.startswith('bad-prime'):assert proof['ScreenFallbackReason']
  proofs.append(dict(Case=name,Proof=proof))
 return dict(Passed=True,NativeFLINTCases=len(cases),AllFourPartsRetained=True,
             BadPrimeRankLossFallbackChecked=True,AllOriginalColumnsExactlyReplayed=True,Cases=proofs)
