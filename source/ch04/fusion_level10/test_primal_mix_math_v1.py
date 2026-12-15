import sys
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path[:0]=[str(W/'local-pydeps'),str(W),'C:/Users/HUAWEI/.codex/worktrees/su3-high-ward-20261209/bfss-bootstrap-public/source/ch04/fusion_level10']
from flint import fmpq as F,fmpq_mat as M,ctx
from high_ward_active_pencil import NativeQuadratic
from full_raw_original_audit_math import interval_psd
from full_raw_primal_mix_math_v1 import evaluate_two_grams,mix_matrix,recover_block,common_mix_weights
Q=NativeQuadratic(F);ctx.prec=1536
# Include genuinely quadratic coordinates, a free radius column, and dyadic rows.
rows=[(0,0,[[0,['1','0']],[1,['0','1']],[2,['1','0']]]),(0,1,[[1,['1/2','0']]]),(1,1,[[0,['2','0']],[2,['-1','0']]])]
candidate=[(F(0),F(-2)),(F(1,4),F(0))];anchor=[Q.ZERO,Q.ZERO]
gc,ga=evaluate_two_grams(iter(rows),candidate,anchor,[1,-1],Q,M,batch_rows=2)
assert gc[0][0]==(F(-11),F(0)) and ga[0][0]==(F(4),F(0))
assert interval_psd(gc,Q).get('NegativeDirectionCertified') and interval_psd(ga,Q).get('StrictPositiveDefinite')
r=recover_block(gc,ga,Q,interval_psd);t=F(r['T']);assert 0<t<1 and r['PSD']['PositiveSemidefiniteCertified']
mixed=[tuple((1-t)*c+t*a for c,a in zip(q,qa)) for q,qa in zip(candidate,anchor)]
direct,_=evaluate_two_grams(iter(rows),mixed,anchor,[1,-1],Q,M)
assert direct==mix_matrix(gc,ga,t,Q),'Affine radius or quadratic coordinate was mixed incorrectly'
common,coefficients=common_mix_weights(['0',str(t),'7/8'],F)
for v,a in zip([F(0),t,F(7,8)],coefficients):assert (1-a)*v+a==common
assert common>=t and interval_psd(mix_matrix(gc,ga,common,Q),Q)['PositiveSemidefiniteCertified']
print('Quadratic affine/radius mixing, exact common-t convex proof and strict PSD recovery passed')
