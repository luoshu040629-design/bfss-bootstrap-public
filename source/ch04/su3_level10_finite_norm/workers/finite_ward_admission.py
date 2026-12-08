"""Build exact finite-outer-row Ward combinations, before any elimination.

This constructs a conservative subset of the generated equations. Its physical
admission still assumes the audited annihilator vectors and the tail criterion.
"""
import hashlib,json
from fractions import Fraction
from pathlib import Path
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a');D=R/'full-generation-20261130/contact-repair-v2';H=Path('/home/yangzhenb/bfss-su3-recovery-20261203/finite-norm-sdp-20261204')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def build_plan():
 validation=read(H.parent/'finite-norm-audit-20261204/tail-kernel-validation.json');path=H.parent/'finite-norm-audit-20261204/exact-tail-kernel-maps.json';assert validation['Passed'] and sha(path)==validation['TailKernelMapsSHA256'];maps=read(path);sector={m['SectorID']:m for m in maps['Maps']};gram=read(R/'gram-contraction-plan.json');projections={}
 for b in gram['Blocks']:
  m=next((sector[r['SectorID']] for r in b['Rows'] if r['SectorID'] in sector),None)
  if m:
   pivot=next(i for i,r in enumerate(b['Rows']) if r['SectorID']==m['SectorID'] and r['SectorRow']==m['PivotRowOneBased']-1);coeff={}
   for i,r in enumerate(b['Rows']):
    if r['SectorID']==m['SectorID']:coeff[i]=tuple(str(-Fraction(q)) for q in m['TailFunctional'][r['SectorRow']])
   projections[b['ID']]={'Pivot':pivot,'Coefficients':coeff}
 index=read(D/'complete-row-contained-ward-column-index.json');descpath=D/'global-Ward/row-descriptors.json'
 if not descpath.exists():descpath=R/'full-generation-20261130/global-Ward/row-descriptors.json'
 descriptors=read(descpath)['ComplexRowDescriptors'];assert len(descriptors)==6519 and hashlib.sha256(json.dumps(descriptors,sort_keys=True,separators=(',',':')).encode()).hexdigest()==index['EquationRowOrderSHA256']
 partition=read(D/'global-Ward/components.json');elpath=D/'global-Ward/global-elimination-index.json';el=read(elpath);assert el['Passed'] and el['ExactRankCertified'] and el['IndependentEqualityRank']==1315
 finite=read(H/'finite-moment-coordinates.json');assert finite['Passed'] and finite['OldGlobalEliminationSHA256']==sha(elpath) and finite['GaugePivotOriginalCoordinate']==6609 and 6609 not in el['PivotOriginalCoordinates']
 oldrow_component={}
 for c in partition['Components']:
  for row in c['Rows']:assert row not in oldrow_component;oldrow_component[row]=c['ID']
 lookup={(r['Block'],r['GramRow'],r['NullPivotRow']):i for i,r in enumerate(descriptors)};reverse={};newrows=[];parents={c['ID']:c['ID'] for c in partition['Components']};dropped=0
 def find(i):
  while parents[i]!=i:parents[i]=parents[parents[i]];i=parents[i]
  return i
 def union(a,b):
  a,b=find(a),find(b)
  if a!=b:parents[b]=a
 for i,r in enumerate(descriptors):
  projection=projections.get(r['Block'])
  if projection and r['GramRow']==projection['Pivot']:dropped+=1;continue
  terms=[(i,('1','0'))]
  if projection:
   q=projection['Coefficients'].get(r['GramRow'],('0','0'))
   if q!=('0','0'):terms.append((lookup[r['Block'],projection['Pivot'],r['NullPivotRow']],q))
  for parity in [0,1]:
   ni=len(newrows);realterms=[(2*j+parity,q) for j,q in terms];comps=sorted(set(oldrow_component[j] for j,q in realterms if j in oldrow_component))
   for c in comps[1:]:union(comps[0],c)
   newrows.append({'OldRealTerms':realterms,'OldComponents':comps})
   for j,q in realterms:reverse.setdefault(j,[]).append((ni,q))
 expected_rank={c['Component']:c['ExactRank'] for c in el['Components']};pivots=set(el['PivotOriginalCoordinates']);groups={}
 for c in partition['Components']:
  key=find(c['ID']);g=groups.setdefault(key,{'ID':key,'Components':[],'NewRows':[],'PivotColumns':[],'ExpectedRank':0});g['Components'].append(c['ID']);g['PivotColumns']+=sorted(set(c['Columns'])&pivots);g['ExpectedRank']+=expected_rank[c['ID']]
 for i,r in enumerate(newrows):
  if r['OldComponents']:groups[find(r['OldComponents'][0])]['NewRows'].append(i)
 groups=sorted(groups.values(),key=lambda g:g['ID']);assert sum(g['ExpectedRank'] for g in groups)==1315
 sources={str(path):sha(path),str(descpath):sha(descpath),str(D/'global-Ward/components.json'):sha(D/'global-Ward/components.json'),str(elpath):sha(elpath),str(R/'gram-contraction-plan.json'):sha(R/'gram-contraction-plan.json')}
 summary=dict(Passed=True,OriginalComplexRowContainedWardRows=6519,FiniteOuterComplexRows=6519-dropped,RemovedOuterComplexRows=dropped,FiniteOuterRealRows=len(newrows),FullGeneratedEqualityRank=1315,ProjectedExceptionalRowsIncluded=False,ExactSubsetByFiniteRowCombination=True,RankRestriction='only the1315 certified pivot columns of the original full system are needed',Groups=[{'ID':g['ID'],'OldComponents':g['Components'],'Rows':len(g['NewRows']),'PivotColumns':len(g['PivotColumns']),'ExpectedRank':g['ExpectedRank']} for g in groups],Sources=sources,FullPhysicalDomainCertified=False)
 return {'Summary':summary,'Groups':groups,'NewRows':newrows,'Reverse':reverse,'Sources':sources}
