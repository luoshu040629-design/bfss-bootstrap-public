"""Exercise the complete exact-to-native path on a small independent pencil."""
import gzip,hashlib,json,sys,uuid
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
W=Path(__file__).resolve().parent;sys.path.insert(0,str(W/'local-pydeps'))
sys.path.insert(0,str(Path(__file__).resolve().parent))
import full_raw_rechart_worker_v1 as X
from flint import fmpq as F,fmpq_mat as M,arb,ctx
from high_ward_gram_entry_chart_v1 import build,transform_rows

def main():
 root=W/('synthetic-rechart-fixture-'+uuid.uuid4().hex[:12]);root.mkdir();X.S=root;X.FETCH.S=root;X.CFG={'CoordinateChartSHA256':'synthetic-chart'}
 support=[dict(I=0,J=1,Coefficients=[[1,['1/2','0']],[2,['0','2']]]),dict(I=0,J=0,Coefficients=[[1,['0','3']],[2,['5','0']]])]
 X.CHART=build(support,F,M);X.ANCHOR=[(F(0),F(0))]*2;X.POWERS=[3,-5]
 a=[[0,0,[[0,['2','0']],[1,['1','0']]]],[0,1,[[2,['0','1']]]],[1,1,[[0,['3','0']],[1,['-1/2','0']]]]]
 b=[[0,0,[[0,['3','0']],[1,['1','0']]]],[0,1,[[2,['0','1']]]],[1,1,[[0,['11/4','0']],[1,['-1/2','0']]]]]
 refs=[]
 for name,rows in [('a.gz',a),('b.gz',b)]:
  p=root/name
  with gzip.open(p,'wt') as stream:
   for row in rows:stream.write(json.dumps(row)+'\n')
  refs.append(dict(Path=str(p),SHA256=hashlib.sha256(p.read_bytes()).hexdigest()))
 # The production guard reserves gigabytes; this tiny fixture writes only KB.
 with patch.object(X.shutil,'disk_usage',return_value=SimpleNamespace(free=100*1024**3)):
  result=X.convert(dict(BlockIndex=0,Order=2,NativeBlock=1,Parts=[dict(Part=0,A=refs[0],B=refs[1])]))
 assert result['ExactFullDerivativeInverseReplayed'] and len(result['Files'])==1
 file=result['Files'][0];ctx.prec=1536;expected={}
 for i,j,row in a:
  transformed=transform_rows(X.CHART,[{k:(F(q[0]),F(q[1])) for k,q in row}],X.ANCHOR,X.POWERS,F,M)[0]
  for k,q in transformed.items():
   if k:expected[(k,1,i+1,j+1)]=(q,result['Rows'][i]+result['Rows'][j])
 seen=set()
 with gzip.open(file['SharedVariables']['Path'],'rt') as stream:
  for line in stream:
   *parts,text=line.split();key=tuple(map(int,parts));assert key not in seen;seen.add(key);q,p=expected[key]
   exact=(arb(q[0])+arb(2).sqrt()*arb(q[1]))*arb(2)**p
   assert (exact-arb(text)).abs_upper()<exact.abs_lower()*arb('1e-250')
 assert seen==set(expected)
 for point,source in [('0.375',a),('1.5',b)]:
  expected={}
  for i,j,row in source:
   c=next((q for k,q in row if k==0),['0','0'])
   if any(F(v) for v in c):expected[(0,1,i+1,j+1)]=-(arb(F(c[0]))+arb(2).sqrt()*arb(F(c[1])))*arb(2)**(result['Rows'][i]+result['Rows'][j])
  seen=set()
  with gzip.open(file['Points'][point]['NativeConstant']['Path'],'rt') as stream:
   for line in stream:
    *parts,text=line.split();key=tuple(map(int,parts));assert key not in seen;seen.add(key);exact=expected[key]
    assert (exact-arb(text)).abs_upper()<exact.abs_lower()*arb('1e-250')
  assert seen==set(expected)
 print('Exact affine pullback, both-radius constants, dyadic Gram congruence, native signs, unique entries and 1e-250 coefficient bounds passed')
if __name__=='__main__':main()
