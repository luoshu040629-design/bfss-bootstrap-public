import sys
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path[:0]=[str(W/'local-pydeps'),str(W),'C:/Users/HUAWEI/.codex/worktrees/su3-high-ward-20261209/bfss-bootstrap-public/source/ch04/fusion_level10']
from flint import fmpq as F
from high_ward_active_pencil import NativeQuadratic
from full_raw_original_audit_math import aggregate
Q=NativeQuadratic(F)
# max K with G(K)=1-K >=0. Native variable y=K/2, objective -2y.
block=dict(ExactCongruencePairingIdentityPassed=True,DerivativeContractions=[(F(-1),F(0))],NegativeConstantPairing=(F(-1),F(0)),
 OriginalMomentComplementarity=(F(1,4),F(0)),NativeComplementarity=(F(1,4),F(0)),OriginalPrimalLinearErrorTerm=Q.ZERO)
r=aggregate([block],[F(3,8)],[[1,['-2','0']]],[0,1],Q)
assert r['OriginalPrimalObjective']==(F(-3,4),F(0)) and r['OriginalDualObjective']==(F(-1),F(0))
assert Q.neg(r['OriginalDualObjective'])==(F(1),F(0)) and all(v==Q.ZERO for v in r['OriginalDualStationarityResidual'])
eps=F(1,1024);changed=dict(block,DerivativeContractions=[(F(-1)+eps,F(0))],OriginalMomentComplementarity=(F(1,4)+eps*F(3,4),F(0)),NativeComplementarity=(F(1,4)+eps*F(3,4),F(0)))
r2=aggregate([changed],[F(3,8)],[[1,['-2','0']]],[0,1],Q)
assert r2['ExactGapIdentitiesPassed'] and any(v!=Q.ZERO for v in r2['OriginalDualStationarityResidual'])
print('Fixed-radius max-K sign, native coordinate scale, exact dual upper value and stationarity gate passed')
