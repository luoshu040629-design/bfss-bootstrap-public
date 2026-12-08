import datetime,gzip,importlib.util,json,pickle,sys,time,traceback
from math import comb
from pathlib import Path
R=Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('core',R/'moment-character-core.py');C=importlib.util.module_from_spec(s);s.loader.exec_module(C)
b,c=map(int,sys.argv[1:]);key='P%d-F%d'%(b,c);done=[];start=time.monotonic()
try:
 cfg=json.loads((R/'moment-character-production-config.json').read_text())
 for name,h in cfg['Sources'].items():assert C.sha(R/name)==h
 grades=next(g['XDegrees'] for g in cfg['Groups'] if g['P']==b and g['F']==c)
 seed=json.loads((R/'moment-character-seeds-result.json').read_text());assert seed['Passed'];seed=next(s for s in seed['Seeds'] if s['Degree']==c)
 assert C.sha(R/seed['Path'])==seed['SHA256']
 with gzip.open(R/seed['Path'],'rb') as f:base=pickle.load(f)
 series=[base]
 for degree in range(1,b+1):
  char=C.extend(series,C.BOSON);series.append(char);assert sum(char.values())==comb(128,c)*comb(71+degree,degree)
  C.save('moment-character-workers/'+key+'.json',dict(Stage='building-P-prefactor',P=degree,F=c,Weights=len(char),Time=datetime.datetime.now().isoformat()))
 series=[series[-1]]
 known=json.loads((R/'SU3-L10-inventory.json').read_text())['grades']
 known={tuple(g['grade']):sum(m['multiplicity'] for m in g['multiplets'] if m['color']==[0,0] and m['spin9_dynkin']==[0,0,0,0]) for g in known}
 for a in range(max(grades)+1):
  assert a+b+c<=10,'packed-weight range proof'
  if a:series.append(C.extend(series,C.BOSON))
  char=series[a];assert sum(char.values())==comb(128,c)*comb(71+b,b)*comb(71+a,a)
  if a in grades:
   count=C.singlets(char)
   if (a,b,c) in known:assert count==known[a,b,c],('existing exact inventory',a,b,c,count)
   done.append(dict(Grade=[a,b,c],Weights=len(char),SingletMoments=count,Passed=True))
  C.save('moment-character-workers/'+key+'.json',dict(Stage='exact-moment-character-count',X=a,P=b,F=c,CompletedGrades=len(done),TotalGrades=len(grades),Weights=len(char),Time=datetime.datetime.now().isoformat(),Seconds=time.monotonic()-start))
 C.save('moment-character-completed/'+key+'.json',dict(Passed=True,Group=key,Grades=done,Sources=cfg['Sources'],Seconds=time.monotonic()-start))
except Exception:
 C.save('moment-character-failures/'+key+'.json',dict(Passed=False,Group=key,Grades=done,Error=traceback.format_exc()));raise
