import sys
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path.insert(0,str(W/'local-pydeps'));sys.path.insert(0,str(Path(__file__).resolve().parent))
from flint import fmpq as F,fmpq_mat as M
from high_ward_active_pencil import NativeQuadratic
from high_ward_gram_entry_chart_v1 import build
from full_raw_global_x2_audit_math_v1 import restore_global_original_q,original_entries_with_radius,objective,replay,aggregate
from high_ward_dual_repair_math_v1 import add,mul,scale
Q=NativeQuadratic(F)
def main():
 support=[dict(I=0,J=1,Coefficients=[[1,['1/2','0']],[2,['0','2']]]),dict(I=0,J=0,Coefficients=[[1,['0','3']],[2,['5','0']]])]
 chart=build(support,F,M);chart.update(AnchorOriginalQ=[['1/7','0'],['-2/9','0']],EntryPowersTwo=[3,-5])
 native=[F(1,11),F(-2,13),F(1,8)];q=restore_global_original_q(chart,native,F,M);assert len(q)==3 and q[-1]==(F(1,8),F(0))
 original=[[0,0,[[0,['2','1/3']],[1,['1','2/5']]]],[0,1,[[2,['0','1']]]],[1,1,[[0,['3','0']],[1,['-1/2','0']]]]]
 radial=[[0,0,['1/3','2/7']],[0,1,['0','0']],[1,1,['-4/9','0']]];entries=list(original_entries_with_radius(iter(original),iter(radial),Q,3))
 sx=[[F(2),F(1,8)],[F(1,8),F(3)]];sy=[[F(7),F(-1,4)],[F(-1,4),F(5)]];block=replay(iter(entries),q,sx,sy,[2,-3],Q,batch_rows=2)
 for sign in [1,-1]:
  result=aggregate([block],q,objective(sign,3),Q);assert result['ExactGapIdentitiesPassed']
  assert result['OriginalPrimalObjective']==(F(sign)*(F(3,8)+native[-1]),F(0))
  assert scale(result['OriginalPrimalObjective'],F(sign))==(F(1,2),F(0))
 for (i,j,row),(ri,rj,d) in zip(original,radial):
  value=Q.ZERO
  for k,c in row:value=add(value,Q.parse(c) if k==0 else mul(Q.parse(c),q[k-1]))
  value=add(value,scale(Q.parse(d),native[-1]));assert block['OriginalMomentGram'][i][j]==value
 print('Free-radius inverse coordinates, original derivative merge, min/max offsets/signs and both exact original gap identities passed')
if __name__=='__main__':main()
