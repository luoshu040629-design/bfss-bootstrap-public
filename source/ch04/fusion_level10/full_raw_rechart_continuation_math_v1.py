"""Exact preparation for a failed fixed-radius run; no live solver is changed."""
from high_ward_gram_entry_chart_v1 import forward,backward,inverse_transpose
from high_ward_dual_repair_math_v1 import add,mul,scale

def dot(left,right,Q):
 assert len(left)==len(right);out=Q.ZERO
 for a,b in zip(left,right):out=add(out,mul(a,b))
 return out

def map_fixed_native_vector(chart,old_native,old_variable_powers,Q,Matrix):
 F=Q.F;anchor=[Q.parse(v) for v in chart['AnchorOriginalQ']];powers=chart['EntryPowersTwo'];n=len(anchor)
 assert len(old_native)==len(powers)==n and len(old_variable_powers)==n+1
 assert chart['RationalMatrix'].nrows()==chart['RationalMatrix'].ncols()==n
 original=[(F(str(v))*F(2)**old_variable_powers[k+1],F(0)) for k,v in enumerate(old_native)]
 centered=[add(q,Q.neg(a)) for q,a in zip(original,anchor)]
 entries=forward(chart,centered,F,Matrix);native=[scale(q,F(2)**(-p)) for q,p in zip(entries,powers)]
 inverse=backward(chart,[scale(q,F(2)**p) for q,p in zip(native,powers)],F,Matrix)
 assert [add(q,a) for q,a in zip(inverse,anchor)]==original,'Failed continuation coordinate roundtrip'
 return dict(OriginalQ=original,NewNativeZ=native,ExactCoordinateRoundtrip=True,NativeRoundingAuditStillRequired=True)

def map_fixed_objective(chart,original_constant,original_coefficients,original_q,native_z,Q,Matrix):
 F=Q.F;anchor=[Q.parse(v) for v in chart['AnchorOriginalQ']];c=[Q.parse(v) for v in original_coefficients]
 assert len(c)==len(anchor)==len(original_q)==len(native_z)==len(chart['EntryPowersTwo'])
 transformed=[scale(q,F(2)**p) for q,p in zip(inverse_transpose(chart,c,F,Matrix),chart['EntryPowersTwo'])]
 offset=add(Q.parse(original_constant),dot(c,anchor,Q))
 before=add(Q.parse(original_constant),dot(c,original_q,Q));after=add(offset,dot(transformed,native_z,Q))
 assert before==after,'Original objective constant or coordinate scaling was lost'
 return dict(Constant=offset,Coefficients=transformed,ExactPhysicalObjective=before,ExactObjectivePairing=True)

def map_native_matrices(old_x,old_y,old_rows,new_rows,F):
 n=len(old_rows);assert len(new_rows)==len(old_x)==len(old_y)==n
 assert all(len(row)==n for row in old_x+old_y)
 assert all(old_x[i][j]==old_x[j][i] and old_y[i][j]==old_y[j][i] for i in range(n) for j in range(i))
 differences=[new-old for new,old in zip(new_rows,old_rows)]
 x=[[old_x[i][j]*F(2)**(differences[i]+differences[j]) for j in range(n)] for i in range(n)]
 y=[[old_y[i][j]*F(2)**(-differences[i]-differences[j]) for j in range(n)] for i in range(n)]
 old_pair=sum((old_x[i][j]*old_y[i][j] for i in range(n) for j in range(n)),F(0))
 new_pair=sum((x[i][j]*y[i][j] for i in range(n) for j in range(n)),F(0));assert old_pair==new_pair
 return dict(X=x,Y=y,ExactPositiveDiagonalCongruence=True,ExactComplementarityPairing=True,NativeParsingPSDAuditStillRequired=True)

def exact_dyadic_decimal(value,F):
 value=F(value);numerator=int(value.p);denominator=int(value.q)
 assert denominator>0 and denominator&(denominator-1)==0,'Matrix continuation scalar was not dyadic'
 exponent=denominator.bit_length()-1
 return str(numerator) if not exponent else str(numerator*5**exponent)+'e-'+str(exponent)

def certified_field_text(value,Q,digits=260):
 from flint import arb,ctx
 value=Q.parse(value)
 if value==Q.ZERO:return dict(Text='0',ExactZero=True,NativeParsingAuditStillRequired=True)
 previous=ctx.prec;bits=max(previous,1536)
 try:
  while True:
   ctx.prec=bits;v=arb(value[0])+arb(2).sqrt()*arb(value[1]);text=v.str(digits,radius=False)
   if not v.contains(0) and (v-arb(text)).abs_upper()<v.abs_lower()*arb('1e-250'):
    return dict(Text=text,RelativeCoefficientErrorUpper='1e-250',IntervalBits=bits,NativeParsingAuditStillRequired=True)
   bits*=2;assert bits<=32768,'Continuation scalar rounding was not certified'
 finally:ctx.prec=previous
