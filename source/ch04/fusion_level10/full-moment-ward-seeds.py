"""Reuse even character seeds and supply the odd supercharge multipliers."""
import gzip,importlib.util,json,pickle,time,traceback
from math import comb
from pathlib import Path
R=Path(__file__).resolve().parent;start=time.monotonic()
s=importlib.util.spec_from_file_location('core',R/'moment-character-core.py');C=importlib.util.module_from_spec(s);s.loader.exec_module(C)
try:
 cfg=json.loads((R/'full-moment-ward-seeds-config.json').read_text())
 for name,h in cfg['Sources'].items():assert C.sha(R/name)==h
 old=json.loads((R/'moment-character-seeds-result.json').read_text());assert old['Passed'];seeds=[]
 for rec in old['Seeds']:
  if rec['Degree']<=4:
   assert C.sha(R/rec['Path'])==rec['SHA256'];seeds.append(rec)
 assert {c['Degree'] for c in seeds}=={0,2,4}
 series=[{0:1}]
 for degree in range(1,4):
  char=C.extend(series,C.FERMION,True);series.append(char);assert sum(char.values())==comb(128,degree)
  if degree==2:
   rec=next(c for c in seeds if c['Degree']==2)
   with gzip.open(R/rec['Path'],'rb') as f:assert pickle.load(f)==char
  else:
   path='full-moment-ward-seeds/F%d.pkl.gz'%degree;h=C.write_char(path,char);seeds.append(dict(Degree=degree,Path=path,SHA256=h,Weights=len(char),Dimension=sum(char.values())))
 result=dict(Passed=True,Seeds=sorted(seeds,key=lambda x:x['Degree']),ExistingEvenSeedsReused=True,IndependentEvenSeedRegressionPassed=True,Seconds=time.monotonic()-start,WardEquationsGenerated=False)
except Exception:
 C.save('full-moment-ward-seeds-result.json',dict(Passed=False,Error=traceback.format_exc()));raise
C.save('full-moment-ward-seeds-result.json',result);print(json.dumps(result))
