import sys
from fractions import Fraction
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path[:0]=[str(W/'local-pydeps'),str(W),'C:/Users/HUAWEI/.codex/worktrees/su3-high-ward-20261209/bfss-bootstrap-public/source/ch04/fusion_level10']
from flint import fmpq as F,fmpq_mat as M,arb,ctx
from high_ward_active_pencil import NativeQuadratic
from high_ward_gram_entry_chart_v1 import build
from full_raw_rechart_continuation_math_v1 import map_fixed_native_vector,map_fixed_objective,map_native_matrices,exact_dyadic_decimal,certified_field_text
from full_raw_original_audit_math import interval_psd
Q=NativeQuadratic(F);ctx.prec=1536
support=[dict(I=0,J=1,Coefficients=[[1,['1/2','0']],[2,['0','2']]]),dict(I=0,J=0,Coefficients=[[1,['0','3']],[2,['5','0']]])]
chart=build(support,F,M);chart.update(AnchorOriginalQ=[['3/8','0'],['-2','0']],EntryPowersTwo=[3,-5])
r=map_fixed_native_vector(chart,[F(7,16),F(-9,32)],[0,-2,4],Q,M)
assert r['OriginalQ']==[(F(7,64),F(0)),(F(-9,2),F(0))]
objective=map_fixed_objective(chart,(F(1,7),F(0)),[(F(0),F(1,9)),(F(3,5),F(0))],r['OriginalQ'],r['NewNativeZ'],Q,M)
assert objective['ExactObjectivePairing'] and objective['Constant']!=(F(1,7),F(0))
old_x=[[F(2),F(1,4)],[F(1,4),F(3)]];old_y=[[F(3),F(-1,8)],[F(-1,8),F(1)]]
mat=map_native_matrices(old_x,old_y,[-2,5],[4,-3],F)
for key in ['X','Y']:assert interval_psd([[(v,F(0)) for v in row] for row in mat[key]],Q)['StrictPositiveDefinite']
for value in [F(0),F(1,16),F(-3,128),F(2)**200,F(5)*F(2)**-900]:
 text=exact_dyadic_decimal(value,F);assert Fraction(text)==Fraction(str(value))
try:exact_dyadic_decimal(F(1,3),F)
except AssertionError:pass
else:raise AssertionError('Non-dyadic matrix serialization was silently rounded')
for value in r['NewNativeZ']+[Q.ZERO]:
 text=certified_field_text(value,Q);assert text['NativeParsingAuditStillRequired']
 if value!=Q.ZERO:
  exact=arb(value[0])+arb(2).sqrt()*arb(value[1]);assert (exact-arb(text['Text'])).abs_upper()<exact.abs_lower()*arb('1e-250')
print('Failed-run continuation: exact vector/objective/constant, reciprocal PSD congruences, dyadic text and quadratic-field rounding passed')
