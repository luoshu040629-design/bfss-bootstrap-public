import hashlib,json,time,traceback
from collections import Counter
from pathlib import Path
R=Path(__file__).resolve().parent;start=time.monotonic()
def read(n):return json.loads((R/n).read_text())
def sha(n):return hashlib.sha256((R/n).read_bytes()).hexdigest()
def save(n,d):
 p=R/n;t=p.with_suffix('.tmp');t.write_text(json.dumps(d,indent=2));t.replace(p)
try:
 cfg=read('full-moment-ward-character-production-config.json')
 for name,h in dict(cfg['Sources'],**cfg['InputHashes']).items():assert sha(name)==h
 records=[];regressions=0;artifacts=[]
 for g in cfg['Groups']:
  key='P%d-F%d'%(g['P'],g['F']);path='full-moment-ward-character-results/'+key+'.json';d=read(path)
  assert d['Passed'] and d['SourceHashes']==cfg['Sources'];records.extend(d['Records']);regressions+=d['OriginalInventoryRegressions'];artifacts.append(dict(Path=path,SHA256=sha(path)))
 assert len({(x['Family'],tuple(x['MultiplierGrade'])) for x in records})==len(records)
 totals=Counter();extra=Counter();channels=Counter()
 for r in records:
  totals[r['Family']]+=r['MultiplierMultiplicity']
  if r['MultiplierMultiplicity']:channels[r['Family']]+=1
  if not r['AlreadyInRowCutoff']:extra[r['Family']]+=r['MultiplierMultiplicity']
 output=dict(Passed=True,Scope='configured product and graded-bracket target multipliers; cutoff is imposed on the resulting Ward polynomial',MomentWeightCutoff=cfg.get('MomentWeightCutoff',20),Families=cfg['Families'],Records=records,MultiplierMultiplicitiesByFamily=dict(totals),NonzeroGradeChannelsByFamily=dict(channels),MultiplierMultiplicitiesBeyondRowCutoffByFamily=dict(extra),OriginalInventoryRegressions=regressions,Artifacts=artifacts,WardEquationsGenerated=False,PhysicalGeneratorProductsNotYetProjected=True,DomainAdmissionPending=True,GramRowCutoffUnchanged=10,SDPStarted=False)
 save('full-moment-ward-character-inventory.json',output)
 result={k:v for k,v in output.items() if k not in ['Records','Artifacts','Families']};result.update(OutputSHA256=sha('full-moment-ward-character-inventory.json'),Seconds=time.monotonic()-start)
except Exception:
 save('full-moment-ward-character-result.json',dict(Passed=False,Error=traceback.format_exc()));raise
save('full-moment-ward-character-result.json',result);print(json.dumps(result))
