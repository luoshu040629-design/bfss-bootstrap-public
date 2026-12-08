"""Check the actual coordinate-transform implementation on completed exact blocks."""
import ast,traceback
from collections import defaultdict
from flint import fmpq_mat
from finite_form_common_v3 import *
started=time.monotonic()
try:
 basis=read(U/'coordinate-basis.json');inverses={};owner={}
 for p in (U/'inverse/results').glob('*.json'):
  info=read(p);assert info['Passed'] and sha(Path(info['Path']))==info['SHA256']
  with gzip.open(info['Path'],'rt') as s:d=json.load(s)
  inverses[d['Group']]={r['Coordinate']:{i:fmpq(q) for i,q in r['Entries'] if i>=1312} for r in d['Inverse']}
  for j in d['Columns']:owner[j]=d['Group']
 code=ast.parse((H/'export_finite_form_strictness_v2.py').read_text());function=next(n for n in code.body if isinstance(n,ast.FunctionDef) and n.name=='transform');namespace=dict(globals());namespace['status']=lambda *a,**k:None;exec(compile(ast.Module(body=[function],type_ignores=[]),'exact-transform-under-test','exec'),namespace)
 selected=[]
 for p in sorted((U/'forms').glob('[0-9][0-9][0-9].json.gz')):
  with gzip.open(p,'rt') as s:d=json.load(s)
  selected += [r for r in d['Forms'] if r['Entries'] and all(j in owner for j,q in r['Entries'])]
  if len(selected)>=512:break
 assert len(selected)>=100;selected=selected[:512];path=U/'transform-validation-input.json.gz';dumpgz(path,dict(Forms=selected));rows,out=namespace['transform'](path,'validation',basis,inverses,owner)
 values={i:(fmpq(i%11-5,7),fmpq(i%3,13)) for i in range(1312,N)};values[1312]=ONE;values[1313]=(fmpq(243,20),fmpq(0));raw={};cp=basis['ColumnSqrt2Powers'];rp=basis['RowSqrt2Powers']
 for group in inverses.values():
  for j,row in group.items():
   v=Z
   for ri,q in row.items():
    a,b=values[ri];v=add(v,(q*a,q*b) if not rp[ri] else (q*b,q*a/2))
   raw[j]=v if not cp[j] else (2*v[1],v[0])
 for (label,row),new in zip(rows,out):
  expected=Z;actual=Z
  for j,q in row.items():expected=add(expected,mul(q,raw[j]))
  for j,q in new.items():actual=add(actual,mul(q,values[j]))
  assert expected==actual,('coordinate transport changed exact Gram value',label)
 save(U/'transform-validation.json',dict(Passed=True,ExactFiniteFormsCompared=len(rows),CompletedInverseGroups=len(inverses),CoordinateValuesInQsqrt2=True,NormalizationAndR2SpecializationIncluded=True,Seconds=time.monotonic()-started));print(json.dumps(read(U/'transform-validation.json')),flush=True)
except BaseException:save(U/'logs/transform-validation.error.json',dict(Error=traceback.format_exc()));raise
