import hashlib,json,traceback
from pathlib import Path
R=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(n,d):
 p=R/n;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,indent=2));t.replace(p)
done=[]
try:
 cfg=json.loads((R/'moment-character-production-config.json').read_text())
 for n,h in cfg['Sources'].items():assert sha(R/n)==h
 for g in cfg['Groups']:
  name='P%d-F%d'%(g['P'],g['F']);d=json.loads((R/'moment-character-completed'/(name+'.json')).read_text())
  assert d['Passed'] and d['Sources']==cfg['Sources'];assert sorted(x['Grade'][0] for x in d['Grades'])==g['XDegrees'];done+=d['Grades']
 assert len(done)==58 and len({tuple(x['Grade']) for x in done})==58
 baseline=json.loads((R/'pure-x6-character-result.json').read_text());assert baseline['Passed']
 assert next(x['SingletMoments'] for x in done if x['Grade']==[6,0,0])==baseline['SingletMoments']
 save('common-moment-character-inventory.json',dict(Passed=True,Grades=sorted(done,key=lambda x:x['Grade']),Scope='exact invariant PBW character dimensions of every Gram contraction output grade',MomentCoefficientMapsBuilt=False,WardRelationsApplied=False))
 save('moment-character-production-result.json',dict(Passed=True,Groups=len(cfg['Groups']),Grades=len(done),NonzeroGrades=sum(x['SingletMoments']>0 for x in done),TotalSingletMomentsBeforeWard=sum(x['SingletMoments'] for x in done),LargestSector=max(x['SingletMoments'] for x in done),OutputSHA256=sha(R/'common-moment-character-inventory.json'),GlobalMomentMapsComplete=False,SDPStarted=False))
except Exception:
 save('moment-character-production-result.json',dict(Passed=False,Grades=len(done),Error=traceback.format_exc()));raise
