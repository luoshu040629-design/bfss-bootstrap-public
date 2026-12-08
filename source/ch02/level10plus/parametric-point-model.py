"""Specialize the once-certified Q(x2) map, without new pointwise elimination."""
import argparse,importlib.util,json,os,sys,time
from fractions import Fraction
from pathlib import Path
r=Path(__file__).resolve().parent;source=r/'next/parametric-model';sys.path.insert(0,str(r/'next/python-libs'))
def load(name):
 spec=importlib.util.spec_from_file_location(name.replace('-','_'),r/(name+'.py'));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
e=load('parametric-elimination');lib=load('gram-reduction-library');a=lib.E;param=load('parametric-rational-library');read=e.read;save=e.save;digest=e.digest
POINTS=[('x0p36','9/25'),('x0p38','19/50'),('x0p39','39/100'),('x0p365','73/200'),('x0p37','37/100'),('x0p40','2/5')]
def case(index):return r/'next/sdp-cases'/('common-'+POINTS[index][0]+'-outer')
def evaluate(poly,value):
 assert all(len(m)<=1 for m in poly)
 return {0 if not m else m[0]:coefficient for m,c in poly.items() if (coefficient:=param.evaluate(c,value))}
def setup(index):
 out=case(index);out.mkdir(parents=True,exist_ok=True);gate=read(source/'symbolic-elimination-result.json');assert gate['Passed'] and gate['AllOriginalMonomialIdentitiesExactlyReconstructed'] and not gate['SpecificPointEliminationRequired'];value=Fraction(POINTS[index][1]);assert value>0
 for name,key in [('parameter-map.jsonl','ParameterMapSHA256'),('parameter-guards.json','ParameterGuardsSHA256'),('symbolic-product-geometry.json','ProductGeometrySHA256')]:assert digest(source/name)==gate[key]
 for condition in read(source/'parameter-guards.json')['NonzeroExactFieldDivisors']:assert param.evaluate(param.decode(condition),value),'exceptional parameter pivot'
 mapping={}
 with (source/'parameter-map.jsonl').open() as f:
  for line in f:
   row=json.loads(line);mapping[row['OriginalCoordinate']]=evaluate(param.decode_poly(row['Terms']),value)
 X=read(source/'common-exact-gate.json')['X2Coordinate'];assert X not in mapping
 if X in read(source/'manifest.json')['OriginalFreeCoordinateIndices']:mapping[X]={0:{1:value}}
 with (out/'evaluated-parameter-map.jsonl').open('w') as f:
  for j,row in sorted(mapping.items()):f.write(json.dumps(dict(OriginalCoordinate=j,Terms=lib.encoded_row(row)),separators=(',',':'))+'\n')
 geometry=read(source/'symbolic-product-geometry.json');objective=evaluate(param.decode_poly(geometry['Objective']),value);square=None if geometry['Square'] is None else evaluate(param.decode_poly(geometry['Square']),value)
 save(out/'evaluated-geometry.json',dict(Objective=lib.encoded_row(objective),Square=None if square is None else lib.encoded_row(square),SquareEqualityStillMandatory=square is not None))
 save(out/'setup.json',dict(Passed=True,X2ExactRational=[value.numerator,value.denominator],CommonSymbolicGateSHA256=digest(source/'symbolic-elimination-result.json'),EvaluatedParameterMapSHA256=digest(out/'evaluated-parameter-map.jsonl'),EvaluatedGeometrySHA256=digest(out/'evaluated-geometry.json'),PointwiseEliminationPerformed=False,ParameterDenominatorsAndPivotsNonzero=True))
def block(index,rank):
 began=time.time();out=case(index);setup=read(out/'setup.json');gate=read(source/'symbolic-elimination-result.json');assert setup['Passed'] and setup['CommonSymbolicGateSHA256']==digest(source/'symbolic-elimination-result.json');proof=gate['Artifacts'][rank];assert digest(proof['ArtifactPath'])==proof['ArtifactSHA256'];assert digest(out/'evaluated-parameter-map.jsonl')==setup['EvaluatedParameterMapSHA256'];mapping={}
 with (out/'evaluated-parameter-map.jsonl').open() as f:
  for line in f:
   row=json.loads(line);mapping[row['OriginalCoordinate']]={j:a.decode(v) for j,v in row['Terms']}
 entries={}
 with Path(proof['ArtifactPath']).open() as f:
  header=json.loads(next(f))
  for line in f:
   row=json.loads(line);value=a.substitute({j:a.decode(c) for j,c in row['Terms']},mapping)
   if value:entries[(row['I'],row['J'])]=value
 original=header['Dimension'];active=sorted({j for pair in entries for j in pair});lookup={j:i+1 for i,j in enumerate(active)};compressed={(lookup[i],lookup[j]):v for (i,j),v in entries.items()};pivots,face=lib.common_face(compressed,len(active)) if active else ([],dict(Rank=0,Nullity=0,ExactKernelVerified=True));selected=[active[i-1] for i in pivots];lookup={j:i+1 for i,j in enumerate(selected)}
 path=out/('block-%02d.jsonl'%(rank+1));temporary=path.with_suffix('.tmp');coordinates=set()
 with temporary.open('w') as f:
  f.write(json.dumps(dict(Dimension=len(selected),OriginalDimension=original,OriginalPrincipalCoordinates=selected,FaceProof=face,CommonSymbolicGateSHA256=setup['CommonSymbolicGateSHA256']),separators=(',',':'))+'\n')
  for (i,j),v in sorted(entries.items()):
   if i in lookup and j in lookup:
    coordinates.update(j for j in v if j);f.write(json.dumps(dict(I=lookup[i],J=lookup[j],Terms=lib.encoded_row(v)),separators=(',',':'))+'\n')
 temporary.replace(path);save(out/('block-%02d-result.json'%(rank+1)),dict(Passed=True,Path=str(path),SHA256=digest(path),Dimension=len(selected),FreeCoordinates=sorted(coordinates),SourceSHA256=proof['ArtifactSHA256'],ExactCommonKernelVerified=True,PointwiseEliminationPerformed=False,Seconds=time.time()-began))
def finish(index):
 out=case(index);setup=read(out/'setup.json');assert setup['Passed'];geometry=read(out/'evaluated-geometry.json');assert digest(out/'evaluated-geometry.json')==setup['EvaluatedGeometrySHA256'];objective={j:a.decode(c) for j,c in geometry['Objective']};square=None if geometry['Square'] is None else {j:a.decode(c) for j,c in geometry['Square']};free={j for j in objective if j};paths=[];proofs=[]
 for rank in range(30):
  p=read(out/('block-%02d-result.json'%(rank+1)));assert p['Passed'] and p['ExactCommonKernelVerified'] and digest(p['Path'])==p['SHA256'];paths.append(Path(p['Path']));proofs.append(p);free.update(p['FreeCoordinates'])
 if square is not None:
  path=out/'block-31.jsonl'
  with path.open('w') as f:
   f.write(json.dumps(dict(Dimension=2,OriginalDimension=2,OriginalPrincipalCoordinates=[1,2],IsOuterSquareRelaxation=True),separators=(',',':'))+'\n')
   for i,j,row in [(1,1,square),(1,2,objective),(2,2,{0:a.ONE})]:
    if row:f.write(json.dumps(dict(I=i,J=j,Terms=lib.encoded_row(row)),separators=(',',':'))+'\n');free.update(k for k in row if k)
  paths.append(path)
 free=sorted(free);save(out/'coordinate-and-objective.json',dict(OriginalFreeCoordinateIndices=free,Objective=lib.encoded_row(objective),Mode='outer',FixedKExactRational=None));targets={direction:out/(direction+'.dat-s') for direction in ['lower','upper']};sizes=lib.write_sdpa(targets,objective,free,paths,1)
 save(out/'result.json',dict(Passed=True,ReadyForSDPB=True,Mode='outer',IsOuterRelaxation=square is not None,AllOriginalProductIdentitiesEnforced=square is None,OriginalModelEquivalenceAtFixedK=False,FixedKExactRational=None,InputFormat='SDPA sparse',X2ExactRational=setup['X2ExactRational'],ReducedSDPBVariables=len(free),SolverPSDBlockDimensions=sizes,AllCommonEliminationIdentitiesVerifiedExactly=True,AllLinearEqualitiesVerifiedExactly=True,AllGramCommonKernelsVerifiedExactly=True,CommonSymbolicGateSHA256=setup['CommonSymbolicGateSHA256'],PointwiseEliminationPerformed=False,SDPA={direction:dict(Path=str(path),SHA256=digest(path),Bytes=path.stat().st_size) for direction,path in targets.items()},ExactBlockFiles=[dict(Path=str(path),SHA256=digest(path)) for path in paths],CoordinateAndObjectiveSHA256=digest(out/'coordinate-and-objective.json'),BoundCertified=False,OriginalCoordinateAuditRequired=True))
def controller():
 for unused in range(5000):
  if (source/'symbolic-elimination-result.json').exists():break
  time.sleep(15)
 else:raise RuntimeError('common symbolic elimination wait timed out')
 base=e.py+' '+str(r/'parametric-point-model.py');jobs=[]
 for index,(name,value) in enumerate(POINTS):
  first=e.submit('common-'+name+'-specialize',base+' setup --point '+str(index),cpus=8)
  blocks=e.submit('common-'+name+'-blocks',base+' block --point '+str(index),dependency=first,array='0-29%24',cpus=8)
  finishjob=e.submit('common-'+name+'-model',base+' finish --point '+str(index),dependency=blocks,cpus=8);jobs.append(finishjob)
 save(source/'point-preparation-submission.json',dict(Passed=True,PointModelJobs=jobs,Points=POINTS,PointwiseEliminationPerformed=False))
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['setup','block','finish','controller']);parser.add_argument('--point',type=int);args=parser.parse_args()
 if args.mode=='controller':controller()
 elif args.mode=='block':block(args.point,int(os.environ['SLURM_ARRAY_TASK_ID']))
 else:globals()[args.mode](args.point)
