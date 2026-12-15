import sys
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path.insert(0,str(W/'local-pydeps'));sys.path.insert(0,str(Path(__file__).resolve().parent))
from flint import fmpq as F,fmpq_mat as M
from high_ward_active_pencil import NativeQuadratic
from high_ward_gram_entry_chart_v1 import build,transform_rows
from high_ward_dual_repair_math_v1 import add,mul,scale
from full_raw_rechart_audit_math_v1 import restore_original_q,replay,aggregate
from full_raw_original_audit_math import block_replay,aggregate as old_aggregate,interval_psd
Q=NativeQuadratic(F)

def main():
 support=[dict(I=0,J=1,Coefficients=[[1,['1/2','0']],[2,['0','2']]]),dict(I=0,J=0,Coefficients=[[1,['0','3']],[2,['5','0']]])]
 chart=build(support,F,M);chart.update(AnchorOriginalQ=[['1/7','0'],['-2/9','0']],EntryPowersTwo=[3,-5]);anchor=[Q.parse(v) for v in chart['AnchorOriginalQ']]
 z=[F(1,11),F(-2,13)];q=restore_original_q(chart,z,F,M);assert any(b for a,b in q)
 entries=[[0,0,[[0,['2','1/3']],[1,['1','2/5']]]],[0,1,[[2,['0','1']]]],[1,1,[[0,['3','0']],[1,['-1/2','0']]]]]
 sx=[[F(2),F(1,8)],[F(1,8),F(3)]];sy=[[F(7),F(-1,4)],[F(-1,4),F(5)]];powers=[3,-4]
 actual=replay(iter(entries),q,sx,sy,powers,Q,batch_rows=2)
 original_objective=[[0,['1/7','2/9']],[1,['3','5/7']],[2,['1/9','-4/11']]]
 result=aggregate([actual],q,original_objective,Q);assert result['ExactGapIdentitiesPassed']
 for i,j,raw in entries:
  row={k:Q.parse(v) for k,v in raw};value=row.get(0,Q.ZERO)
  for k,c in row.items():
   if k:value=add(value,mul(c,q[k-1]))
  assert value==actual['OriginalMomentGram'][i][j]
  transformed=transform_rows(chart,[row],anchor,chart['EntryPowersTwo'],F,M)[0];native_value=transformed.get(0,Q.ZERO)
  for k,c in transformed.items():
   if k:native_value=add(native_value,scale(c,z[k-1]))
  assert value==native_value
 # Independently compare every legacy scalar/matrix field for a rational q.
 rational_x=[F(1,17),F(-3,19)];paired=[(v,F(0)) for v in rational_x]
 legacy=block_replay(iter(entries),rational_x,sx,sy,[0,0,0],powers,Q);modern=replay(iter(entries),paired,sx,sy,powers,Q,batch_rows=1)
 for key in ['OriginalMomentGram','OriginalGramMinusNativeX','DerivativeContractions','NegativeConstantPairing','NativeComplementarity','OriginalMomentComplementarity','OriginalPrimalLinearErrorTerm']:
  assert legacy[key]==modern[key],key
 old=old_aggregate([legacy],rational_x,original_objective,[0,0,0],Q);new=aggregate([modern],paired,original_objective,Q)
 for key,value in old.items():assert new[key]==value,key
 # Native X PSD cannot mask a negative direction in the actual moment Gram.
 negative=replay(iter([[0,0,[[0,['-1','0']]]],[1,1,[[0,['1','0']]]]]),paired,sx,sy,powers,Q)
 assert interval_psd(negative['OriginalMomentGram'],Q)['NegativeDirectionCertified']
 print('Quadratic inverse coordinates, original pencils, affine objectives, both exact gap identities, legacy equivalence and negative-Gram rejection passed')
if __name__=='__main__':main()
