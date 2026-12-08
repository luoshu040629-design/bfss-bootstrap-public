"""Recover all native moments from the common map and its symbolic specialization."""
import argparse,hashlib,json,os,re,time
from decimal import Decimal,getcontext
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
r=Path(__file__).resolve().parent;getcontext().prec=390
read=lambda p:json.loads(Path(p).read_text())
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(p,value):
 p=Path(p);tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(value,separators=(',',':')));tmp.replace(p)
@lru_cache(maxsize=131072)
def coefficient(encoded):return sum((Decimal(n)/Decimal(d)*Decimal(rad).sqrt() for rad,n,d in encoded),Decimal(0))
def evaluate(terms,values):return sum((coefficient(tuple(tuple(x) for x in c))*(values[j] if j else Decimal(1)) for j,c in terms),Decimal(0))
def audit_input(work):
 normal=work/'candidate-result.json';diagnostic=work/'diagnostic-state.json'
 if normal.exists():
  assert not diagnostic.exists(),'Do not mix a diagnostic snapshot with a production candidate'
  return read(normal)
 assert work.parent.name.startswith('diagnostic-review-') and diagnostic.exists(),'A production candidate or explicitly isolated diagnostic snapshot is required'
 candidate=read(diagnostic);assert candidate.get('DiagnosticOnly') is True and candidate.get('SourceFrozenState') is True and candidate.get('NotForBoundAcceptance') is True and candidate.get('BoundCertified') is False
 return candidate
def setup(case,attempt,direction):
 assert all(re.fullmatch('[a-z0-9_-]+',x) for x in [case,attempt,direction]);model=r/'next/sdp-cases'/case;work=r/'next/sdp-runs'/case/attempt/direction;seal=read(model/'result.json');candidate=audit_input(work);gate=r/'next/parametric-model/common-exact-gate.json'
 bits=int(candidate.get('PrecisionBits',1024));getcontext().prec=390 if bits<=1024 else max(390,(bits*30103+99999)//100000+120)
 assert seal['Passed'] and candidate['SolverExitedSuccessfully'] and candidate['InputSHA256']==seal['SDPA'][direction]['SHA256'];assert read(gate)['Passed'] and seal['CommonSymbolicGateSHA256']==digest(r/'next/parametric-model/symbolic-elimination-result.json');target=work/'reconstruction';target.mkdir(exist_ok=True);return model,work,seal,target
def seed(case,attempt,direction):
 model,work,seal,target=setup(case,attempt,direction);common=r/'next/parametric-model';free=set(read(common/'manifest.json')['OriginalFreeCoordinateIndices']);values={j:Decimal(0) for j in free};vector=read(work/'free-original-coordinates.json');assert len(vector['Indices'])==len(set(vector['Indices']))==len(vector['Values']) and set(vector['Indices'])<=free
 for j,v in zip(vector['Indices'],vector['Values']):values[j]=Decimal(v);assert values[j].is_finite()
 point=r/'next/sdp-cases'/case.removesuffix('-folded');proof=read(point/'setup.json');assert proof['X2ExactRational']==seal['X2ExactRational'] and digest(point/'evaluated-parameter-map.jsonl')==proof['EvaluatedParameterMapSHA256'];mapping={}
 with (point/'evaluated-parameter-map.jsonl').open() as f:
  for line in f:
   row=json.loads(line);j=row['OriginalCoordinate'];assert j in free and j not in mapping and j not in vector['Indices'];mapping[j]=row['Terms']
 assert set(vector['Indices'])|set(mapping)==free,'solver coordinates and parameter pivots must cover every common free coordinate'
 assert all(not({j for j,c in row if j}&set(mapping)) for row in mapping.values());values.update({j:evaluate(row,values) for j,row in mapping.items()});tasks=[];zeros=[]
 for comp in read(common/'common-exact-gate.json')['Components']:
  p=Path(comp['ProofPath']);assert digest(p)==comp['ProofSHA256'];cert=read(p);assert cert['Passed'] and cert['ExactOriginalEquationsVerified'];d=p.parent
  if cert['FreeCoordinates']:
   for rank in range(256):
    part=read(d/('part-%03d-result.json'%rank));assert part['Passed'] and part['Parts']==256 and part['Rank']==rank;tasks.append(dict(Path=part['NativePath'],SHA256=part['NativeSHA256'],PivotRows=part['PivotRows'],Component=comp['Component']))
  else:zeros.append(dict(Path=cert['OriginalCoordinateMapPath'],SHA256=cert['OriginalCoordinateMapSHA256'],Rank=cert['Rank']))
 assert len(tasks)==768;save(target/'plan.json',dict(Tasks=tasks,ZeroMaps=zeros,NativeRealCoordinates=146308));save(target/'seed.json',dict(Passed=True,Values=[[j,str(v)] for j,v in sorted(values.items())],SolverVectorSHA256=digest(work/'free-original-coordinates.json'),CaseSealSHA256=digest(model/'result.json'),PointSetupSHA256=digest(point/'setup.json'),CommonGateSHA256=digest(common/'common-exact-gate.json'),Tasks=768));print(json.dumps(dict(Passed=True,Tasks=768,CommonFreeCoordinates=len(free))))
def part(case,attempt,direction,rank):
 model,work,seal,target=setup(case,attempt,direction);seed=read(target/'seed.json');assert seed['Passed'];task=read(target/'plan.json')['Tasks'][rank];assert digest(task['Path'])==task['SHA256'];values={j:Decimal(v) for j,v in seed['Values']};output=[]
 with Path(task['Path']).open() as f:
  for line in f:
   row=json.loads(line);assert row['OriginalCoordinate'] not in values;value=evaluate(row['Terms'],values);assert value.is_finite();output.append([row['OriginalCoordinate'],str(value)])
 assert len(output)==task['PivotRows'];save(target/('part-%03d.json'%rank),dict(Passed=True,Rank=rank,Values=output,SourceSHA256=task['SHA256'],SeedSHA256=digest(target/'seed.json')))
def merge(case,attempt,direction):
 model,work,seal,target=setup(case,attempt,direction);seed=read(target/'seed.json');assert seed['CaseSealSHA256']==digest(model/'result.json') and seed['SolverVectorSHA256']==digest(work/'free-original-coordinates.json');plan=read(target/'plan.json');values={j:Decimal(v) for j,v in seed['Values']};sha=digest(target/'seed.json')
 for rank,task in enumerate(plan['Tasks']):
  part=read(target/('part-%03d.json'%rank));assert part['Passed'] and part['Rank']==rank and part['SeedSHA256']==sha and part['SourceSHA256']==task['SHA256']
  for j,v in part['Values']:assert j not in values;values[j]=Decimal(v)
 for zero in plan['ZeroMaps']:
  assert digest(zero['Path'])==zero['SHA256'];count=0
  with Path(zero['Path']).open() as f:
   for line in f:
    row=json.loads(line);j=row['OriginalCoordinate'];assert j not in values and not row['Terms'];values[j]=Decimal(0);count+=1
  assert count==zero['Rank']
 point=Fraction(*seal['X2ExactRational']);prescribed={1:point,2:Fraction(0),3:Fraction(1,2),4:Fraction(0),5:Fraction(-1,2),6:Fraction(0),9:Fraction(1,2),10:Fraction(0)}
 assert set(range(1,146309))-set(values)==set(prescribed)
 for j,q in prescribed.items():values[j]=Decimal(q.numerator)/Decimal(q.denominator)
 assert all(values[j].is_finite() for j in range(1,146309));save(work/'original-coordinate-values.json',dict(Indices=list(range(1,146309)),Values=[str(values[j]) for j in range(1,146309)],AllOriginalCoordinatesReconstructed=True,PrecisionDigits=getcontext().prec,SolverVectorSHA256=seed['SolverVectorSHA256'],IsOuterRelaxation=seal['IsOuterRelaxation'],AllOriginalProductIdentitiesEnforced=seal['AllOriginalProductIdentitiesEnforced'],X2ExactRational=seal['X2ExactRational'],CommonSymbolicMapUsed=True));(work/'original-audit').mkdir(exist_ok=True);print(json.dumps(dict(Passed=True,NativeRealCoordinates=146308)))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['seed','part','merge']);p.add_argument('--case',required=True);p.add_argument('--attempt',default='common-map');p.add_argument('--direction',choices=['lower','upper'],required=True);args=p.parse_args();base=(args.case,args.attempt,args.direction)
 if args.mode=='part':part(*base,int(os.environ['SLURM_ARRAY_TASK_ID']))
 else:globals()[args.mode](*base)
