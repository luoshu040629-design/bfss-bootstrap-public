"""Assemble certified common maps and reduce cones/products before choosing x2."""
import argparse,hashlib,importlib.util,json,os,subprocess,time
from pathlib import Path
r=Path(__file__).resolve().parent;d=r/'next/parametric-elimination';lift=r/'next/parametric-lift';out=r/'next/parametric-model'
spec=importlib.util.spec_from_file_location('elimination',r/'parametric-elimination.py');e=importlib.util.module_from_spec(spec);spec.loader.exec_module(e)
read=e.read;save=e.save;digest=e.digest

def records(path):
 with Path(path).open() as f:
  for line in f:yield json.loads(line)

def line(f,row):f.write(json.dumps(row,separators=(',',':'))+'\n')

def aggregate():
 out.mkdir(exist_ok=True);plan=read(d/'plan.json');source=read(lift/'result.json');catalog=read(lift/'coordinate-map.json')
 assert source['Passed'] and source['AllNonlinearProductIdentitiesRetained'] and not source['X2SpecializedBeforeElimination']
 assert digest(lift/'coordinate-map.json')==source['CoordinateMapSHA256'] and digest(lift/'monomial-relations.json')==source['MonomialRelationsSHA256']
 assert digest(lift/'components-inventory.json')==source['ComponentInventorySHA256']
 required=set(catalog['AllSourceCoordinates'])|{x['Index'] for x in catalog['ProductCoordinates']};allpivots=set();weights={};free=set();proofs=[];generators=read(lift/'field.json')['Generators'];totalrows=0
 rational=out/'common-map.rational.jsonl';native=out/'common-map.native.jsonl'
 with rational.with_suffix('.tmp').open('w') as rf,native.with_suffix('.tmp').open('w') as nf:
  for c in plan['Components']:
   comp=d/('component-%04d'%c['Index']);own=read(comp/'plan.json');resultpath=comp/('exact-result.json' if (comp/'exact-result.json').exists() else 'candidate-exact-result.json');result=read(resultpath)
   assert result['Passed'] and result['ExactOriginalEquationsVerified'] and result['InputSHA256']==c['SHA256'] and result['Rows']==c['Rows']
   assert digest(c['Path'])==c['SHA256'] and digest(own['GaugePath'])==own['GaugeSHA256']
   gauge=read(own['GaugePath']);assert gauge['ExactRationalGauge'] and gauge['IntrinsicFieldRank']==0 and gauge['Generators']==generators
   for j,w in gauge['VariableWeightMasks']:assert j not in weights;weights[j]=w
   fset=set(result['FreeCoordinates']);assert not (free&fset);free.update(fset);pivots=set()
   npath=Path(result['OriginalCoordinateMapPath']);assert digest(npath)==result['OriginalCoordinateMapSHA256']
   with npath.open() as f:
    for text in f:
     row=json.loads(text);j=row['OriginalCoordinate'];assert j not in pivots and j not in allpivots and j not in fset and all(not k or k in fset for k,v in row['Terms']);pivots.add(j);nf.write(text)
     if not fset:assert not row['Terms'];line(rf,row)
   assert pivots|fset==set(c['Coordinates']) and len(pivots)==result['Rank'];allpivots.update(pivots);required.update(c['Coordinates'])
   if fset:
    merged=read(comp/'merge-result.json');assert merged['NativeSHA256']==result['OriginalCoordinateMapSHA256'];assert digest(merged['RationalPath'])==merged['RationalSHA256'];rpivots=set()
    with Path(merged['RationalPath']).open() as f:
     for text in f:
      row=json.loads(text);assert row['OriginalCoordinate'] not in rpivots and all(not k or k in fset for k,n,den in row['Terms']);rpivots.add(row['OriginalCoordinate']);rf.write(text)
    assert rpivots==pivots
   totalrows+=result['Rows'];proofs.append(dict(Component=c['Index'],ProofPath=str(resultpath),ProofSHA256=digest(resultpath),NativeMapSHA256=result['OriginalCoordinateMapSHA256'],Rows=result['Rows'],Rank=result['Rank']))
 assert totalrows==source['EqualityRows'] and not allpivots&free
 extra=required-set(weights);free.update(extra)
 for j in extra:weights[j]=0
 assert free|allpivots==required
 for p in [rational,native]:p.with_suffix('.tmp').replace(p)
 save(out/'gauge.json',dict(ExactRationalGauge=True,IntrinsicFieldRank=0,Generators=generators,VariableWeightMasks=sorted(weights.items())))
 save(out/'manifest.json',dict(OriginalFreeCoordinateIndices=sorted(free),Rank=len(allpivots),Rows=totalrows,Components=proofs,OriginalFreeCoordinateBasisPreserved=True))
 (out/'empty-zero-map.jsonl').write_text('')
 obs={catalog['X2Coordinate'],catalog['X2SquareCoordinate']}
 for relation in catalog['ProductCoordinates']:obs.add(relation['Index']);obs.update(relation['Factors'])
 objective=read(lift/'objective.json')
 with (out/'observables-source.jsonl').open('w') as f:
  line(f,dict(Kind='all-monomial-factors-plus-objective',Dimension=0))
  for j in sorted(obs):line(f,dict(I=j,J=0,Indices=[j],Coefficients=[[[1,'1','1']]],Constant=[]))
  line(f,dict(I=0,J=0,**objective))
 paths=[rational,native,out/'gauge.json',out/'manifest.json',out/'observables-source.jsonl']
 result=dict(Passed=True,Stage='common-linear-elimination-certified',Rows=totalrows,Rank=len(allpivots),FreeCoordinates=len(free),X2Coordinate=catalog['X2Coordinate'],X2SquareCoordinate=catalog['X2SquareCoordinate'],X2IsFree=catalog['X2Coordinate'] in free,AllProductIdentitiesRetained=True,SpecializedX2=False,OrdinarySDPReady=False,Components=proofs,Artifacts={p.name:digest(p) for p in paths})
 save(out/'common-exact-gate.json',result);print(json.dumps({k:v for k,v in result.items() if k not in ['Components','Artifacts']}),flush=True)

def reduce(rank):
 gate=read(out/'common-exact-gate.json');assert gate['Passed'] and not gate['SpecializedX2'];source=read(lift/'result.json')
 for name in ['gauge.json','manifest.json','common-map.rational.jsonl']:assert digest(out/name)==gate['Artifacts'][name]
 if rank<30:
  item=source['Cones'][rank];path=Path(item['Path']);assert digest(path)==item['SHA256'];expected=item['Rows']
 else:
  path=out/'observables-source.jsonl';assert digest(path)==gate['Artifacts'][path.name];expected=sum(1 for _ in path.open())-1
 target=out/('observables.jsonl' if rank==30 else 'block-%02d.jsonl'%(rank+1));report=out/('reduction-%02d.gmp.json'%rank)
 subprocess.run([str(d/'bin/gram-substitute'),str(path),str(out/'gauge.json'),str(out/'manifest.json'),str(out/'common-map.rational.jsonl'),str(out/'empty-zero-map.jsonl'),str(target),str(report)],check=True)
 proof=read(report);assert proof['Passed'] and proof['SourceRows']==expected
 save(out/('reduction-%02d.json'%rank),dict(Passed=True,SourceSHA256=digest(path),ArtifactPath=str(target),ArtifactSHA256=digest(target),CommonGateSHA256=digest(out/'common-exact-gate.json'),GMPReportSHA256=digest(report),Rows=expected))

def products():
 spec=importlib.util.spec_from_file_location('products',r/'product-linear-consequences.py');p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p);a=p.a
 gate=read(out/'common-exact-gate.json');proof=read(out/'reduction-30.json');assert proof['Passed'] and digest(out/'observables.jsonl')==proof['ArtifactSHA256'] and proof['CommonGateSHA256']==digest(out/'common-exact-gate.json')
 observed={x['I']:{(() if j==0 else (j,)):a.decode(v) for j,v in x['Terms']} for x in list(records(out/'observables.jsonl'))[1:]}
 catalog=read(lift/'coordinate-map.json');X=catalog['X2Coordinate'];assert observed.get(X,{}),'symbolic x2 was identically zero in the common map'
 binding=dict(observed[X]);p.add_scaled(binding,{(X,):a.ONE},{1:a.Q(-1)})
 save(out/'parameter-binding.json',dict(Index=X,Meaning='reconstructed original X2 equals the external symbolic parameter',Terms=[dict(Factors=list(m),Coefficient=a.encode(c)) for m,c in sorted(binding.items())]))
 relations=read(lift/'monomial-relations.json');result=[];counts={'Zero':0,'Affine':0,'X2DependentAffine':0,'OtherQuadratic':0}
 for relation in relations:
  i,j=relation['Factors'];v=dict(observed.get(relation['Index'],{}));p.add_scaled(v,p.multiply(observed.get(i,{}),observed.get(j,{})),{1:a.Q(-1)})
  high={m:c for m,c in v.items() if len(m)==2};kind='Zero' if not v else ('Affine' if not high else ('X2DependentAffine' if all(X in m for m in high) else 'OtherQuadratic'));counts[kind]+=1
  result.append(dict(Index=relation['Index'],OriginalFactors=relation['Factors'],Kind=kind,Terms=[dict(Factors=list(m),Coefficient=a.encode(c)) for m,c in sorted(v.items())]))
 save(out/'reduced-product-identities.json',result);save(out/'objective.json',dict(Terms=[[0 if not m else m[0],a.encode(c)] for m,c in sorted(observed.get(0,{}).items())],Expression='K=-PP/2'))
 save(out/'products-result.json',dict(Passed=True,Total=len(result),Counts=counts,X2RemainsSymbolic=True,X2SquareDefinitionRetained=True,AllMonomialIdentitiesExactlySubstituted=True,ReducedProductIdentitiesSHA256=digest(out/'reduced-product-identities.json'),ParameterBindingSHA256=digest(out/'parameter-binding.json'),ObjectiveSHA256=digest(out/'objective.json'),OrdinarySDPReady=False))
 print((out/'products-result.json').read_text(),flush=True)

def controller():
 out.mkdir(exist_ok=True);plan=read(d/'plan.json')
 for unused in range(5000):
  if all((d/('component-%04d'%c['Index'])/'exact-result.json').exists() or (d/('component-%04d'%c['Index'])/'candidate-exact-result.json').exists() for c in plan['Components']):break
  save(out/'controller-status.json',dict(Stage='waiting-for-common-exact-maps',Time=time.time()));time.sleep(15)
 else:raise RuntimeError('common-map wait timed out')
 aggregate();base=e.py+' '+str(r/'parametric-common-model.py')
 job=e.submit('common-gram-substitution',base+' reduce',array='0-30%31',cpus=8)
 productsjob=e.submit('common-product-identities',base+' products',dependency=job,cpus=8)
 save(out/'controller-status.json',dict(Stage='common-gram-and-product-reduction',SubstitutionJob=job,ProductJob=productsjob,Time=time.time()))

if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['aggregate','reduce','products','controller']);args=parser.parse_args()
 if args.mode=='reduce':reduce(int(os.environ['SLURM_ARRAY_TASK_ID']))
 else:globals()[args.mode]()
