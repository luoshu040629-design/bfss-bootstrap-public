import importlib.util,json,time,traceback
from math import comb
from pathlib import Path
R=Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('core',R/'moment-character-core.py');C=importlib.util.module_from_spec(s);s.loader.exec_module(C)
started=time.monotonic();done=[]
try:
 series=[{0:1}]
 for degree in range(7):
  if degree:series.append(C.extend(series,C.FERMION,True))
  char=series[degree];assert sum(char.values())==comb(128,degree)
  if degree%2==0:
   path='moment-character-seeds/F%d.pkl.gz'%degree;digest=C.write_char(path,char)
   done.append(dict(Degree=degree,Path=path,SHA256=digest,Weights=len(char),Dimension=sum(char.values()),SingletMoments=C.singlets(char)))
  C.save('moment-character-seeds-progress.json',dict(Stage='exact-fermion-character-seeds',Degree=degree,Weights=len(char),Seconds=time.monotonic()-started))
 C.save('moment-character-seeds-result.json',dict(Passed=True,Seeds=done,Seconds=time.monotonic()-started))
except Exception:
 C.save('moment-character-seeds-result.json',dict(Passed=False,Seeds=done,Error=traceback.format_exc()));raise
