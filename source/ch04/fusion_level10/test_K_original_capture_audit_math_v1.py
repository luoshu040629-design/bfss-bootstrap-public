import sys
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path.insert(0,str(W/'local-pydeps'));sys.path.insert(0,str(Path(__file__).resolve().parent))
from flint import fmpq as F,fmpq_mat as M
from high_ward_active_pencil import NativeQuadratic
from high_ward_gram_entry_chart_v1 import build,transform_rows
from high_ward_dual_repair_math_v1 import add,mul
from full_raw_rechart_audit_math_v1 import restore_original_q,replay as raw_replay,aggregate
from full_raw_audit_batched import replay as native_replay
from K_original_capture_audit_math_v1 import recenter
Q=NativeQuadratic(F)
chart=build([dict(I=0,J=1,Coefficients=[[1,['1/2','0']],[2,['0','2']]]),dict(I=0,J=0,Coefficients=[[1,['0','3']],[2,['5','0']]])],F,M)
chart.update(EntryPowersTwo=[3,-5],AnchorOriginalQ=[['1/7','2/11'],['-2/9','-1/13']]);anchor=[Q.parse(v) for v in chart['AnchorOriginalQ']];z=[F(1,11),F(-2,13)];q=restore_original_q(chart,z,F,M)
rows=[[0,0,[[0,['2','1/3']],[1,['1','2/5']]]],[0,1,[[2,['0','1']]]],[1,1,[[0,['3','0']],[1,['-1/2','0']]]]]
mapped=transform_rows(chart,[{k:Q.parse(v) for k,v in row} for i,j,row in rows],anchor,chart['EntryPowersTwo'],F,M)
entries=[[i,j,[[k,Q.serial(v)] for k,v in sorted(row.items())]] for (i,j,_),row in zip(rows,mapped)]
sx=[[F(2),F(1,8)],[F(1,8),F(3)]];sy=[[F(7),F(-1,4)],[F(-1,4),F(5)]];powers=[3,-4]
reference=raw_replay(iter(rows),q,sx,sy,powers,Q,batch_rows=2);transformed=native_replay(iter(entries),z,sx,sy,[0,0,0],powers,Q,batch_rows=2);actual=recenter(transformed,chart,Q,M)
for key in ['OriginalMomentGram','OriginalGramMinusNativeX','DerivativeContractions','NegativeConstantPairing','NativeComplementarity','OriginalMomentComplementarity','OriginalPrimalLinearErrorTerm']:
 assert actual[key]==reference[key],key
assert actual['NativeChartNegativeConstantPairing']!=actual['NegativeConstantPairing'],'This example must detect a missing anchor correction'
objective=[[0,['1/7','2/9']],[1,['3','5/7']],[2,['1/9','-4/11']]]
expected=aggregate([reference],q,objective,Q);result=aggregate([actual],q,objective,Q)
for key in ['OriginalPrimalObjective','OriginalDualObjective','OriginalSignedObjectiveGap','OriginalDualStationarityResidual','OriginalPrimalLinearErrorTerm','OriginalDualLinearErrorTerm']:assert result[key]==expected[key],key
assert result['ExactGapIdentitiesPassed']
print('Independent raw-pencil replay matches the transformed audit, original dual contractions, unshifted constants, signed objectives and exact gap identities')
