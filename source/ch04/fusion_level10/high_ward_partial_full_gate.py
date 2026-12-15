"""Native exact/rounding/sign/partition checks before full pilot export."""
import gzip,hashlib,json,os,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import fmpq,arb,ctx
 import high_ward_partial_full_export as X
 from high_ward_partial_pencil import AffineChart,Quadratic
 ctx.prec=1536;ctx.threads=1;X.Q=Quadratic(fmpq);Q=X.Q;X.S=S;X.WORKERS=8;X.BASE=fmpq(243,20)
 X.POINTS=[dict(Text='0.375',Radius=fmpq(81,8)),dict(Text='1.5',Radius=fmpq(81,2))]
 X.CHART=AffineChart(3,[2,3],[[[1,['1','0']],[2,['2','0']],[3,['0','1']],[4,['3','0']],[5,['4','0']]]],4,5,Q)
 X.CHART.prepare_batches();X.WEIGHTS=[fmpq(1),fmpq(2),fmpq(3)]
 source=S/'fixture.json.gz';rows=[[0,0,[[0,['5','1']],[1,['2','1']],[2,['3','0']]]],
  [0,1,[[3,['1','0']]]],[1,1,[[2,['1','0']]]],[2,2,[[0,['3','0']]]]]
 with gzip.open(source,'wt') as f:json.dump(dict(Entries=rows),f)
 X.REC=dict(BlockIndex=7,SolverOrder=3,ExactPath=str(source));X.DERIVATIVE={(0,0):Q.parse(['2','-1']),(1,2):Q.parse(['1','2'])}
 X.KEPT=[[0,2],[0,1,2]];exact_results=[];numeric_results=[]
 for parts in [1,4]:
  X.PARTS=parts;X.BLOCKDIR=S/('parts-'+str(parts));X.BLOCKDIR.mkdir(exist_ok=True)
  manifests=X.run_parts(X.substitute_part,parts);coords=set();expected=None
  for rec in manifests:
   meta=X.read(rec['Manifest']);own={tuple(x) for x in meta['Coordinates']};assert not coords.intersection(own);coords.update(own)
   expected=expected or meta['ExpectedCoverageSHA256'];assert expected==meta['ExpectedCoverageSHA256']
  assert X.coordinate_hash(coords)==expected and len(coords)==5
  results=[r for chunk in X.run_parts(X.numeric_part,parts) for r in chunk];ex={};num={}
  for result in results:
   point=result['Point'];ex.setdefault(point,[]);num.setdefault(point,[])
   with gzip.open(result['ExactCachePath'],'rt') as f:ex[point].extend(json.loads(line) for line in f)
   with gzip.open(result['NativeCachePath'],'rt') as f:num[point].extend(line.strip() for line in f)
  exact_results.append({p:sorted(v) for p,v in ex.items()});numeric_results.append({p:sorted(v) for p,v in num.items()})
 assert exact_results[0]==exact_results[1] and numeric_results[0]==numeric_results[1]
 checks=0
 for pi,point in enumerate(X.POINTS):
  tag=point['Text'];expected={}
  for i,j,row in exact_results[0][tag]:
   for k,q in row:expected[k,8,i+1,j+1]=Q.neg(Q.parse(q)) if k==0 else Q.parse(q)
  for line in numeric_results[0][tag]:
   raw=line.split();key=tuple(map(int,raw[:4]));q=expected.pop(key)
   value=arb(q[0])+arb(2).sqrt()*arb(q[1]);assert (value-arb(raw[4])).abs_upper()<value.abs_upper()*arb('1e-240');checks+=1
  assert not expected
 hashes={name:X.sha(HERE/name) for name in ['high_ward_partial_full_export.py','high_ward_partial_pencil.py','high_ward_partial_sdp_export.py','high_ward_partial_export_plan.py','high_ward_partial_full_gate.py']}
 X.save(S/'result.json',dict(Passed=True,OnePartEqualsFourPartExactly=True,MissingParameterOnlyEntriesIncluded=True,
  RadiusAndEliminatedObjectiveChartTested=True,PrincipalIndicesRenumbered=True,AllNativeConstantsHaveSDPASign=True,
  NumericCoefficientChecks=checks,NumericDigits=260,PrecisionBits=512,NativeForkedFourPartExecutionVerified=True,
  AllVariablesAndBothPointsReplayed=True,SourceSHA256=hashes))
if __name__=='__main__':main()
