"""Exact original-coordinate primal/dual identities over Q(sqrt(2)).

PSD is a separate interval check on the exact moment pencil. Native X being
positive does not establish positivity of the reconstructed moment matrix.
"""
def scaled_variables(values,powers,F):
 assert len(powers)==len(values)+1 and powers[0]==0
 return [F(v)*F(2)**powers[k+1] for k,v in enumerate(values)]
def matrix_congruence(matrix,powers,F,sign=1):
 n=len(matrix);assert len(powers)==n and all(len(row)==n for row in matrix)
 return [[matrix[i][j]*F(2)**(sign*(powers[i]+powers[j])) for j in range(n)] for i in range(n)]
def rational_pairing(a,b,F):
 n=len(a);return sum((a[i][i]*b[i][i] for i in range(n)),F(0))+2*sum((a[i][j]*b[i][j] for i in range(n) for j in range(i)),F(0))
def field_pairing(a,b,Q):
 value=Q.ZERO
 for i in range(len(a)):
  for j in range(i+1):value=Q.add(value,Q.scale(a[i][j],b[i][j]*(1 if i==j else 2)))
 return value
def block_replay(entries,scaled_x,scaled_X,scaled_Y,variable_powers,row_powers,Q):
 F=Q.F;n=len(row_powers);x=scaled_variables(scaled_x,variable_powers,F)
 X=matrix_congruence(scaled_X,row_powers,F,-1);Z=matrix_congruence(scaled_Y,row_powers,F,1)
 assert all(X[i][j]==X[j][i] and Z[i][j]==Z[j][i] for i in range(n) for j in range(i))
 gram=[[Q.ZERO]*n for _ in range(n)];derivatives=[Q.ZERO for _ in x];constant=Q.ZERO;seen=set();count=0
 for i,j,raw in entries:
  assert 0<=i<=j<n and (i,j) not in seen;seen.add((i,j));row={};value=Q.ZERO;weight=Z[i][j]*(1 if i==j else 2)
  for k,qraw in raw:
   assert 0<=k<=len(x) and k not in row;q=Q.parse(qraw);row[k]=q;count+=1
   if k==0:value=Q.add(value,q);constant=Q.add(constant,Q.scale(q,weight))
   else:
    value=Q.add(value,Q.scale(q,x[k-1]));derivatives[k-1]=Q.add(derivatives[k-1],Q.scale(q,weight))
  gram[i][j]=gram[j][i]=value
 return finalize_replay(gram,derivatives,constant,scaled_x,scaled_X,scaled_Y,variable_powers,row_powers,Q,count)
def finalize_replay(gram,derivatives,constant,scaled_x,scaled_X,scaled_Y,variable_powers,row_powers,Q,count):
 F=Q.F;n=len(row_powers);x=scaled_variables(scaled_x,variable_powers,F)
 X=matrix_congruence(scaled_X,row_powers,F,-1);Z=matrix_congruence(scaled_Y,row_powers,F,1)
 assert all(X[i][j]==X[j][i] and Z[i][j]==Z[j][i] for i in range(n) for j in range(i))
 residual=[[Q.add(gram[i][j],(-X[i][j],F(0))) for j in range(n)] for i in range(n)]
 native=rational_pairing(scaled_X,scaled_Y,F);original_xz=rational_pairing(X,Z,F);assert native==original_xz
 comp=field_pairing(gram,Z,Q);error=field_pairing(residual,Z,Q)
 assert Q.add(Q.add(comp,(-native,F(0))),Q.neg(error))==Q.ZERO
 scaled_gram=[[Q.scale(gram[i][j],F(2)**(row_powers[i]+row_powers[j])) for j in range(n)] for i in range(n)]
 return dict(OriginalVariables=x,OriginalMomentGram=gram,ScaledExactMomentGramForPSD=scaled_gram,
  OriginalGramMinusNativeX=residual,OriginalDualMatrix=Z,ScaledDualForPSD=scaled_Y,
  DerivativeContractions=derivatives,NegativeConstantPairing=Q.neg(constant),
  NativeComplementarity=(native,F(0)),OriginalMomentComplementarity=comp,OriginalPrimalLinearErrorTerm=error,
  ExactCongruencePairingIdentityPassed=True,ExactCoefficientRecords=count,
  OriginalDualPSDHasExactCongruenceWitness=True,PhysicalBoundCertified=False)
def aggregate(blocks,scaled_x,scaled_objective,variable_powers,Q):
 F=Q.F;x=scaled_variables(scaled_x,variable_powers,F);n=len(x);objective={}
 for k,qraw in scaled_objective:
  assert 0<=k<=n and k not in objective;objective[k]=Q.scale(Q.parse(qraw),F(2)**(-variable_powers[k]))
 c0=objective.get(0,Q.ZERO);primal=c0;dual=c0;derivatives=[Q.ZERO for _ in x];comp=native=error=Q.ZERO
 for k,v in enumerate(x,1):primal=Q.add(primal,Q.scale(objective.get(k,Q.ZERO),v))
 for b in blocks:
  assert b['ExactCongruencePairingIdentityPassed'];dual=Q.add(dual,b['NegativeConstantPairing'])
  comp=Q.add(comp,b['OriginalMomentComplementarity']);native=Q.add(native,b['NativeComplementarity']);error=Q.add(error,b['OriginalPrimalLinearErrorTerm'])
  assert len(b['DerivativeContractions'])==n
  derivatives=[Q.add(a,v) for a,v in zip(derivatives,b['DerivativeContractions'])]
 residual=[Q.add(objective.get(k+1,Q.ZERO),Q.neg(v)) for k,v in enumerate(derivatives)];dual_error=Q.ZERO
 for q,v in zip(residual,x):dual_error=Q.add(dual_error,Q.scale(q,v))
 gap=Q.add(primal,Q.neg(dual));identity=Q.add(Q.add(gap,Q.neg(comp)),Q.neg(dual_error))
 identity_x=Q.add(Q.add(Q.add(gap,Q.neg(native)),Q.neg(error)),Q.neg(dual_error));assert identity==identity_x==Q.ZERO
 return dict(OriginalPrimalObjective=primal,OriginalDualObjective=dual,OriginalSignedObjectiveGap=gap,
  OriginalDualStationarityResidual=residual,OriginalMomentComplementarity=comp,NativeComplementarity=native,
  OriginalPrimalLinearErrorTerm=error,OriginalDualLinearErrorTerm=dual_error,ExactGapIdentitiesPassed=True,
  OriginalObjectiveConstantIncluded=True,PSDChecksStillRequired=True,PhysicalBoundCertified=False)

def interval_psd(matrix,Q,initial_bits=1536,max_bits=32768):
 """Certify signs of the exact candidate; no tolerance turns a negative pivot positive."""
 n=len(matrix);assert all(len(row)==n for row in matrix)
 assert all(matrix[i][j]==matrix[j][i] for i in range(n) for j in range(i))
 keep=[];zero_rows=[]
 for i in range(n):
  if matrix[i][i]==Q.ZERO:
   nonzero=next((j for j in range(n) if matrix[i][j]!=Q.ZERO),None)
   if nonzero is not None:return dict(PositiveSemidefiniteCertified=False,NegativeDirectionCertified=True,
    Method='exact-negative-two-by-two-principal-minor',Indices=[i,nonzero],ZeroDiagonal=True,OffDiagonalExactlyNonzero=True)
   zero_rows.append(i)
  else:keep.append(i)
 if not keep:return dict(PositiveSemidefiniteCertified=True,StrictPositiveDefinite=n==0,NegativeDirectionCertified=False,Method='exact-zero-matrix',ExactZeroRows=zero_rows)
 from flint import arb,ctx
 old=ctx.prec;bits=initial_bits;last=None
 try:
  while True:
   ctx.prec=bits;root=arb(2).sqrt();a=[[arb(matrix[i][j][0])+root*arb(matrix[i][j][1]) for j in keep] for i in keep]
   size=len(a);l=[[arb(0) for _ in range(size)] for _ in range(size)];d=[];last=None
   for j in range(size):
    pivot=a[j][j]-sum((d[k]*l[j][k]*l[j][k] for k in range(j)),arb(0));assert pivot.is_finite()
    if not pivot>0:
     last=dict(PositiveSemidefiniteCertified=False,NegativeDirectionCertified=bool(pivot<0),
      Method='interval-LDL-of-exact-candidate',IntervalBits=bits,Pivot=keep[j],PivotEnclosure=pivot.str(100),ExactZeroRows=zero_rows);break
    d.append(pivot);l[j][j]=arb(1)
    for i in range(j+1,size):l[i][j]=(a[i][j]-sum((l[i][k]*d[k]*l[j][k] for k in range(j)),arb(0)))/pivot
   if last is None:return dict(PositiveSemidefiniteCertified=True,StrictPositiveDefinite=not zero_rows,NegativeDirectionCertified=False,
    Method='interval-LDL-of-exact-candidate',IntervalBits=bits,ExactZeroRows=zero_rows)
   if last['NegativeDirectionCertified']:return last
   if bits==max_bits:last['InconclusiveAtMaximumAuditPrecision']=True;return last
   bits=min(max_bits,2*bits)
 finally:ctx.prec=old
