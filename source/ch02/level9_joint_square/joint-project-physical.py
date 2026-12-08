"""Exactly impose x, s=x^2 and u=x*m, then replay the original primal model."""
import argparse,hashlib,importlib.util,json,time
from decimal import Decimal as D,ROUND_CEILING,getcontext
from fractions import Fraction as Q
from pathlib import Path
ROOT=Path(__file__).resolve().parent;getcontext().prec=800
def mod(name,path):
    s=importlib.util.spec_from_file_location(name,ROOT/path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
A=mod('assemble','joint-assemble.py');E=A.E;AUD=mod('audit','joint-audit.py')
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
p=argparse.ArgumentParser();p.add_argument('--source',default='xmin-probe');p.add_argument('--target',default='physical-projection');p.add_argument('--x2',default='0.3556631');args=p.parse_args();source=ROOT/'solves'/args.source;work=ROOT/'solves'/args.target;assert not work.exists();work.mkdir();(work/'audit').mkdir()
if args.x2=='auto':
    proposed=D(read(source/'candidate-result.json')['X2Candidate']);grid=D('1e-7');args.x2=str(min(D('0.356'),((proposed+grid)/grid).to_integral_value(rounding=ROUND_CEILING)*grid))
x=Q(args.x2);assert 0<x<=Q(89,250);coords=read(ROOT/'model/coordinates.json');observables={int(j):{k:E.decode(v) for k,v in row} for j,row in coords['Observables'].items()};index=dict(coords['OriginalToCompact']);rows=[A.addrow(observables[coords['X']],{0:{1:-x}}),A.addrow(observables[coords['Square']],{0:{1:-x*x}})]
for original,product in coords['Products']:rows.append(A.addrow(observables[product],observables[index[original]],-x))
path=work/'rank-one-equations.jsonl'
with path.open('w') as f:
    for row in rows:
        if row:A.line(f,A.enc(row))
report=E.compile_exact(path,work/'rank-one-exact.json');assert report['Passed'] and report['ExactOriginalEquationsVerified'];mapping={}
with Path(report['OriginalCoordinateMapPath']).open() as f:
    for l in f:
        d=json.loads(l);mapping[d['OriginalCoordinate']]={j:E.decode(v) for j,v in d['Terms']}
raw=read(source/'free-coordinates.json');assert raw['Indices']==coords['OriginalFreeCoordinateIndices'];y=dict(zip(raw['Indices'],map(D,raw['Values'])));y[0]=D(1);projected=dict(y)
for j,row in mapping.items():projected[j]=AUD.terms([[k,E.encode(v)] for k,v in row.items()],y)
if 'ExtraSquareCoordinate' in coords:
    kval=AUD.terms(coords['Objectives']['K'],projected);projected[coords['ExtraSquareCoordinate']]=kval*kval
(work/'free-coordinates.json').write_text(json.dumps(dict(Indices=raw['Indices'],Values=[str(projected[j]) for j in raw['Indices']])));AUD.reconstruct(work);k=AUD.terms(coords['Objectives']['K'],projected)
result=dict(Passed=True,Method='exact projection of the joint candidate onto the original fixed-x affine equations',X2Exact=[x.numerator,x.denominator],X2Candidate=str(D(x.numerator)/D(x.denominator)),KCandidate=str(k),AdditionalExactRank=report['Rank'],ExactRankOneIdentitiesVerified=True,SourceFreeSHA256=sha(source/'free-coordinates.json'),ProjectedFreeSHA256=sha(work/'free-coordinates.json'),RequiresAllOriginalNonlinearEqualityAndPrimalPSDChecks=True,PhysicalPrimalVerifiedNumerically=False);(work/'projection-result.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
