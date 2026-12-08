"""Specialize seven exact points; share immutable warm matrices and variable coefficients."""
import traceback
from fractions import Fraction
from finite_form_common_v3 import *
import kmm7_point_specializer_v1 as specialize
POINTS=[('0.320','x0320'),('0.325','x0325'),('0.330','x0330'),('0.335','x0335'),('0.375','x0375'),('0.450','x0450'),('0.550','x0550')]
rank=int(os.environ['SLURM_PROCID']);assert int(os.environ['SLURM_NTASKS'])==7;point,key=POINTS[rank];L=U/'k-minmax-seven-v1';L.mkdir(exist_ok=True);root=L/key;root.mkdir(exist_ok=True);(root/'logs').mkdir(exist_ok=True)
try:
 target=root/'prepared.json'
 if target.exists():assert read(target)['Point']==point;raise SystemExit(0)
 source_root=root/'source-model';os.environ['SEVEN_POINT_ROOT']=str(source_root);result=specialize.specialize(specialize.parse_x2(point));assert result['Passed'];source_path=Path(result['ModelPath']);source=read(source_path);assert source['X2Exact']==str(Fraction(point)) and source['R2Exact']==str(Fraction(point)*27);records=source['BlockRecords'][:348];orders=source['Orders'][:348];assert len(records)==len(orders)==348
 models={}
 for phase,sign in [('min',1),('max',-1)]:
  header=root/(phase+'-header.gz')
  with gzip.open(header,'wt',compresslevel=1) as stream:stream.write('* sdpb.objectiveConst 0\n5338\n348\n'+' '.join(map(str,orders))+'\n'+' '.join([str(sign)]+['0']*5337)+'\n')
  model=dict(Passed=True,Point=point,X2Exact=str(Fraction(point)),R2Exact=source['R2Exact'],Objective='minimize K' if sign==1 else 'maximize K via minimize -K',ObjectiveSign=sign,PhysicalKOneBasedIndex=1,Variables=5338,Blocks=348,Orders=orders,TauRemoved=True,TraceCapRemoved=True,Uncapped=True,Header=dict(Path=str(header),SHA256=sha(header),Bytes=header.stat().st_size),BlockRecords=records,SourceModelPath=str(source_path),SourceModelSHA256=sha(source_path),CoordinateEquivalenceSHA256=source['CoordinateEquivalenceSHA256'],PrecisionBits=512,OriginalPhysicalDomainAssumptionsUnchanged=True,NumericalBoundCertified=False)
  path=root/(phase+'-input.json');save(path,model);models[phase]=dict(Path=str(path),SHA256=sha(path))
 origin_key='x0335' if point=='0.335' else 'x045';origin=U/'k-minimization-v1'/origin_key/'seed';old=read(origin/'manifest.json');assert old['Passed'] and old['All348SeedXStrictlyPositive'] and old['All348SeedYStrictlyPositive'];seed=root/'seed-min';seed.mkdir(exist_ok=True)
 for name,digest in old['Files'].items():
  src=origin/name;dest=seed/name;assert sha(src)==digest
  if dest.exists():assert sha(dest)==digest
  else:os.link(str(src),str(dest))
 same_point=point in ('0.450','0.335')
 if same_point:
  previous_source=read(Path(read(origin.parent/'source-snapshot.json')['SourceModelPath']))
  for new,prev in zip(records,previous_source['BlockRecords'][:348]):
   with gzip.open(new['ConstantsPath'],'rt') as s:a=json.load(s)
   with gzip.open(prev['ConstantsPath'],'rt') as s:b=json.load(s)
   assert a['Order']==b['Order'] and a['Entries']==b['Entries']
 manifest=dict(old,Point=point,ModelSHA256=models['min']['SHA256'],OriginalPrimalPointCertified=bool(point=='0.450' and old['OriginalPrimalPointCertified']),WarmSourcePoint='0.335' if origin_key=='x0335' else '0.450',SeedFilesAreImmutableHashCheckedLinks=True,SamePointConstantsExactlyReplayed=same_point,TargetDualFeasibilityCertified=False,NumericalBoundCertified=False)
 save(seed/'manifest.json',manifest);prepared=dict(Passed=True,Point=point,Key=key,Models=models,SeedPath=str(seed),WarmSourcePoint=manifest['WarmSourcePoint'],WarmPrimalPointCertified=manifest['OriginalPrimalPointCertified'],Variables=5338,Blocks=348,Uncapped=True,TauRemoved=True,TraceCapRemoved=True,PrecisionBits=512);save(target,prepared)
 if rank==0:
  deadline=time.monotonic()+1800
  while not all((L/k/'prepared.json').exists() for _,k in POINTS):
   assert not any((L/k/'logs/prepare.error.json').exists() for _,k in POINTS);assert time.monotonic()<deadline;time.sleep(.5)
  points=[read(L/k/'prepared.json') for _,k in POINTS];assert all(p['Passed'] for p in points);save(L/'prepared.json',dict(Passed=True,Points=points,AllSevenPointsReady=True,Variables=5338,Blocks=348));print(json.dumps(dict(Passed=True,Points=[p['Point'] for p in points])),flush=True)
except SystemExit:pass
except BaseException:save(root/'logs/prepare.error.json',dict(Error=traceback.format_exc()));raise
