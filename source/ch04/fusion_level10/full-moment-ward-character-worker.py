"""Count every potential Ward multiplier at total moment weight at most20.

This is a character inventory, with no extra Gram rows or Ward equations.
The ground-state and operator-domain hypotheses are retained explicitly.
"""
import gzip,importlib.util,json,pickle,sys,time,traceback
from math import comb
from pathlib import Path
from ward_scope import eligible, output_shift
R=Path(__file__).resolve().parent;start=time.monotonic();b,c=map(int,sys.argv[1:]);key='P%d-F%d'%(b,c)
s=importlib.util.spec_from_file_location('core',R/'moment-character-core.py');C=importlib.util.module_from_spec(s);s.loader.exec_module(C)
def read(n):return json.loads((R/n).read_text())
try:
 cfg=read('full-moment-ward-character-production-config.json')
 for name,h in cfg['Sources'].items():assert C.sha(R/name)==h
 task=next(g for g in cfg['Groups'] if (g['P'],g['F'])==(b,c));degrees=task['XDegrees']
 seedrec=read('full-moment-ward-seeds-result.json');assert seedrec['Passed'];seed=next(x for x in seedrec['Seeds'] if x['Degree']==c);assert C.sha(R/seed['Path'])==seed['SHA256']
 with gzip.open(R/seed['Path'],'rb') as f:base=pickle.load(f)
 series=[base]
 for degree in range(1,b+1):
  series.append(C.extend(series,C.BOSON));assert sum(series[-1].values())==comb(128,c)*comb(71+degree,degree)
 data_root=Path(cfg.get('DataRoot',str(R)))
 series=[series[-1]];known={tuple(g['grade']):g for g in json.loads((data_root/'SU3-L10-inventory.json').read_text())['grades']};records=[];regressions=0
 for a in range(max(degrees)+1):
  if a:series.append(C.extend(series,C.BOSON))
  char=series[a];assert sum(char.values())==comb(128,c)*comb(71+b,b)*comb(71+a,a)
  if a not in degrees:continue
  grade=(a,b,c);weight=2*a+4*b+3*c
  for family in cfg['Families']:
   if not eligible(family,grade,cfg.get('MomentWeightCutoff',20)):continue
   lam=C.pack(tuple(family['Color'])+tuple(family['SpinDoubled']))
   count=sum(v*char.get(lam+w,0) for w,v in C.DEN.items());assert count>=0
   if grade in known:
    expected=sum(m['multiplicity'] for m in known[grade]['multiplets'] if m['color']==family['Color'] and m['spin9_doubled_orthonormal']==family['SpinDoubled'])
    assert count==expected,('independent complete original row inventory',family['Name'],grade,count,expected);regressions+=1
   records.append(dict(Family=family['Name'],Operation=family.get('Operation','product'),MultiplierGrade=list(grade),MultiplierWeight=weight,GeneratorWeight=family['GeneratorWeight'],OutputWeightBound=weight+output_shift(family),MultiplierMultiplicity=count,AlreadyInRowCutoff=(weight<=10),Passed=True))
  C.save('full-moment-ward-character-progress/'+key+'.json',dict(Stage='exact-target-irrep-character-count',X=a,P=b,F=c,Weights=len(char),Records=len(records),Seconds=time.monotonic()-start))
 result=dict(Passed=True,Group=key,Records=records,OriginalInventoryRegressions=regressions,Seconds=time.monotonic()-start,SourceHashes=cfg['Sources'],WardEquationsGenerated=False,DomainAdmissionPending=True)
except Exception:
 C.save('full-moment-ward-character-results/'+key+'.json',dict(Passed=False,Error=traceback.format_exc(),Seconds=time.monotonic()-start));raise
C.save('full-moment-ward-character-results/'+key+'.json',result);print(json.dumps({k:v for k,v in result.items() if k not in ('Records','SourceHashes')}))
