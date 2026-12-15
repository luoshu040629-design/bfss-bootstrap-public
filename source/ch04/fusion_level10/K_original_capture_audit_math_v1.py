"""Undo the exact coordinate Jacobian and anchor in original dual pairings."""
from high_ward_gram_entry_chart_v1 import radical,product
from high_ward_dual_repair_math_v1 import add,mul,scale

def original_contractions(chart,gz,F,Matrix):
 # q=a+B^-1 D z, hence g_q=B^T D^-1 g_z.
 values=[radical(a/F(2)**p,b/F(2)**p,r,F) for (a,b),p,r in zip(gz,chart['EntryPowersTwo'],chart['RowRadicalPowers'])]
 values=product(chart['RationalMatrix'].transpose(),values,F,Matrix)
 return [radical(a,b,-p,F) for (a,b),p in zip(values,chart['ColumnRadicalPowers'])]

def recenter(block,chart,Q,Matrix):
 gq=original_contractions(chart,block['DerivativeContractions'],Q.F,Matrix);shift=Q.ZERO
 for g,raw in zip(gq,chart['AnchorOriginalQ']):shift=add(shift,mul(g,Q.parse(raw)))
 result=dict(block,DerivativeContractions=gq,NegativeConstantPairing=add(block['NegativeConstantPairing'],shift),NativeChartNegativeConstantPairing=block['NegativeConstantPairing'],ExactAnchorConstantCorrection=shift,OriginalUnshiftedDualConstantRestored=True)
 return result
