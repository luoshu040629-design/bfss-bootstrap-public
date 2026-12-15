"""Original-coordinate audit for a rational native vector in a Q(sqrt2) chart.

No residual is rounded or clipped. Native X/Y remain rational; the inverse
coordinate chart can make the original q an exact quadratic-field vector.
"""
from high_ward_gram_entry_chart_v1 import backward
from high_ward_dual_repair_math_v1 import add,mul,scale
from full_raw_original_audit_math import matrix_congruence,rational_pairing,field_pairing

def load_chart(path,F,Matrix):
 import gzip,json
 with gzip.open(path,'rt') as stream:raw=json.load(stream)
 assert raw['Variables']==488 and raw['PhysicalConesPreserved']==348 and raw['NoConstraintsDeleted']
 inverse=Matrix([[F(v) for v in row] for row in raw['RationalInverse']]);assert inverse.nrows()==inverse.ncols()==488
 return dict(RationalInverse=inverse,RowRadicalPowers=raw['RowRadicalPowers'],ColumnRadicalPowers=raw['ColumnRadicalPowers'],
  EntryPowersTwo=raw['EntryPowersTwo'],AnchorOriginalQ=raw['AnchorOriginalQ'],InputManifestSHA256=raw['InputManifestSHA256'],GlobalPlanSHA256=raw['GlobalPlanSHA256'])

def restore_original_q(chart,native_z,F,Matrix):
 assert len(native_z)==len(chart['AnchorOriginalQ'])==len(chart['EntryPowersTwo'])
 values=[(F(str(z))*F(2)**p,F(0)) for z,p in zip(native_z,chart['EntryPowersTwo'])]
 restored=backward(chart,values,F,Matrix)
 return [add(q,(F(raw[0]),F(raw[1]))) for q,raw in zip(restored,chart['AnchorOriginalQ'])]

def replay(entries,original_q,native_X,native_Y,row_powers,Q,matrix_factory=None,batch_rows=32):
 if matrix_factory is None:
  from flint import fmpq_mat
  matrix_factory=fmpq_mat
 F=Q.F;n=len(row_powers);x=[Q.parse(v) for v in original_q];values=[(F(1),F(0))]+x
 X=matrix_congruence(native_X,row_powers,F,-1);Z=matrix_congruence(native_Y,row_powers,F,1)
 assert all(X[i][j]==X[j][i] and Z[i][j]==Z[j][i] for i in range(n) for j in range(i))
 v=matrix_factory(len(values),2)
 for k,(a,b) in enumerate(values):v[k,0]=a;v[k,1]=b
 gram=[[Q.ZERO]*n for _ in range(n)];derivatives=[Q.ZERO]*len(x);constant=Q.ZERO;count=0;checks=0;seen=set();batch=[]
 def flush():
  nonlocal constant,count,checks
  ma=matrix_factory(len(batch),len(values));mb=matrix_factory(len(batch),len(values));w=matrix_factory(1,len(batch))
  for r,(i,j,row) in enumerate(batch):
   w[0,r]=Z[i][j]*(1 if i==j else 2);keys=set()
   for k,raw in row:
    assert 0<=k<len(values) and k not in keys;keys.add(k);a,b=Q.parse(raw);ma[r,k]=a;mb[r,k]=b;count+=1
  av=ma*v;bv=mb*v;da=w*ma;db=w*mb
  for r,(i,j,row) in enumerate(batch):
   q=(av[r,0]+2*bv[r,1],av[r,1]+bv[r,0]);gram[i][j]=gram[j][i]=q
   if checks<2:
    expected=Q.ZERO
    for k,raw in row:expected=add(expected,mul(Q.parse(raw),values[k]))
    assert q==expected;checks+=1
  constant=add(constant,(da[0,0],db[0,0]))
  for k in range(len(x)):derivatives[k]=add(derivatives[k],(da[0,k+1],db[0,k+1]))
  batch.clear()
 for i,j,row in entries:
  assert 0<=i<=j<n and (i,j) not in seen;seen.add((i,j));batch.append((i,j,row))
  if len(batch)==batch_rows:flush()
 if batch:flush()
 residual=[[add(gram[i][j],(-X[i][j],F(0))) for j in range(n)] for i in range(n)]
 native=rational_pairing(native_X,native_Y,F);assert native==rational_pairing(X,Z,F)
 comp=field_pairing(gram,Z,Q);error=field_pairing(residual,Z,Q)
 assert add(add(comp,(-native,F(0))),Q.neg(error))==Q.ZERO
 scaled_gram=[[scale(gram[i][j],F(2)**(row_powers[i]+row_powers[j])) for j in range(n)] for i in range(n)]
 return dict(OriginalVariables=x,OriginalMomentGram=gram,ScaledExactMomentGramForPSD=scaled_gram,OriginalGramMinusNativeX=residual,
  OriginalDualMatrix=Z,ScaledDualForPSD=native_Y,DerivativeContractions=derivatives,NegativeConstantPairing=Q.neg(constant),
  NativeComplementarity=(native,F(0)),OriginalMomentComplementarity=comp,OriginalPrimalLinearErrorTerm=error,
  ExactCongruencePairingIdentityPassed=True,ExactCoefficientRecords=count,NativeBatchReferenceChecks=checks,
  OriginalDualPSDHasExactCongruenceWitness=True,ExactQuadraticOriginalCandidate=True,PhysicalBoundCertified=False)

def aggregate(blocks,original_q,original_objective,Q):
 F=Q.F;x=[Q.parse(v) for v in original_q];objective={}
 for k,raw in original_objective:
  assert 0<=k<=len(x) and k not in objective;objective[k]=Q.parse(raw)
 c0=objective.get(0,Q.ZERO);primal=c0;dual=c0;comp=native=error=Q.ZERO;derivatives=[Q.ZERO]*len(x)
 for k,q in enumerate(x,1):primal=add(primal,mul(objective.get(k,Q.ZERO),q))
 for b in blocks:
  assert b['ExactCongruencePairingIdentityPassed'];dual=add(dual,b['NegativeConstantPairing']);comp=add(comp,b['OriginalMomentComplementarity'])
  native=add(native,b['NativeComplementarity']);error=add(error,b['OriginalPrimalLinearErrorTerm']);assert len(b['DerivativeContractions'])==len(x)
  derivatives=[add(a,v) for a,v in zip(derivatives,b['DerivativeContractions'])]
 rho=[add(objective.get(k+1,Q.ZERO),Q.neg(v)) for k,v in enumerate(derivatives)];weighted=Q.ZERO
 for r,q in zip(rho,x):weighted=add(weighted,mul(r,q))
 gap=add(primal,Q.neg(dual));assert add(add(gap,Q.neg(comp)),Q.neg(weighted))==Q.ZERO
 assert add(add(add(gap,Q.neg(native)),Q.neg(error)),Q.neg(weighted))==Q.ZERO
 return dict(OriginalPrimalObjective=primal,OriginalDualObjective=dual,OriginalSignedObjectiveGap=gap,OriginalDualStationarityResidual=rho,
  OriginalMomentComplementarity=comp,NativeComplementarity=native,OriginalPrimalLinearErrorTerm=error,OriginalDualLinearErrorTerm=weighted,
  ExactGapIdentitiesPassed=True,OriginalObjectiveConstantIncluded=True,PSDChecksStillRequired=True,ExactQuadraticOriginalCandidate=True,PhysicalBoundCertified=False)
