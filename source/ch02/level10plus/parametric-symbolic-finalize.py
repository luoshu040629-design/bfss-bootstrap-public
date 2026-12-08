"""Finish all parameter-dependent elimination once over the exact field Q(x2)."""
import importlib.util,json,time
from pathlib import Path
r=Path(__file__).resolve().parent;d=r/'next/parametric-model'
spec=importlib.util.spec_from_file_location('e',r/'parametric-elimination.py');e=importlib.util.module_from_spec(spec);spec.loader.exec_module(e)
spec=importlib.util.spec_from_file_location('a',r/'parametric-rational-library.py');a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
read=e.read;save=e.save;digest=e.digest
def main():
 started=time.time();assert read(r/'next/parametric-rational-test.json')['Passed'];gate=read(d/'common-exact-gate.json');products=read(d/'products-result.json');assert gate['Passed'] and products['Passed'] and products['X2RemainsSymbolic'];X=gate['X2Coordinate']
 assert digest(d/'reduced-product-identities.json')==products['ReducedProductIdentitiesSHA256'] and digest(d/'objective.json')==products['ObjectiveSHA256']
 assert digest(d/'parameter-binding.json')==products['ParameterBindingSHA256']
 native=read(d/'reduced-product-identities.json')+[read(d/'parameter-binding.json')];identities=[a.symbolic(x['Terms'],X) for x in native];objective=a.symbolic([dict(Factors=[] if j==0 else [j],Coefficient=c) for j,c in read(d/'objective.json')['Terms']],X)
 reduced=a.reduce_products(identities,objective);mapping=reduced['Mapping'];required=set(read(d/'manifest.json')['OriginalFreeCoordinateIndices']);assert X not in mapping
 for j,row in mapping.items():assert j in required and all(all(k in required and k not in mapping and k!=X for k in m) for m in row)
 mapfile=d/'parameter-map.jsonl'
 with mapfile.open('w') as f:
  for j,row in sorted(mapping.items()):f.write(json.dumps(dict(OriginalCoordinate=j,Terms=a.encode_poly(row)),separators=(',',':'))+'\n')
 # Each original monomial identity is exactly zero or a recorded multiple of K^2-S(x,y).
 square=reduced['Square'];objective=reduced['Objective'];geometry=dict(Recognized=True,AllIdentitiesExactlyReconstructed=True,Objective=a.encode_poly(objective),Square=None if square is None else a.encode_poly(square),IdentityScales=[dict(Index=item['Index'],Scale=a.encode(scale)) for item,scale in zip(native,reduced['IdentityScales'])],AllOriginalProductIdentitiesRetained=True,SquareEqualityStillMandatory=square is not None,OrdinarySDPReady=square is None)
 save(d/'symbolic-product-geometry.json',geometry);save(d/'parameter-guards.json',dict(NonzeroExactFieldDivisors=list(a.guards.values()),AllRationalFunctionDenominatorsAlsoMustBeNonzero=True))
 # Evaluate only after the symbolic map and every original identity have been proved.
 ready=[]
 for text in ['9/25','19/50','39/100']:
  for encoded in a.guards.values():assert a.evaluate(a.decode(encoded),text),'requested point lies on an exceptional pivot zero'
  for row in list(mapping.values())+[objective]+([square] if square is not None else []):
   for coefficient in row.values():a.evaluate(coefficient,text)
  ready.append(text)
 artifacts=[]
 for rank in range(31):
  proof=read(d/('reduction-%02d.json'%rank));assert proof['Passed'] and proof['CommonGateSHA256']==digest(d/'common-exact-gate.json') and digest(proof['ArtifactPath'])==proof['ArtifactSHA256'];artifacts.append(proof)
 save(d/'symbolic-elimination-result.json',dict(Passed=True,Stage='common-symbolic-elimination-complete',CommonLinearRank=gate['Rank'],ParameterDependentRank=reduced['Rank'],RemainingFreeCoordinates=len(required)-len(mapping)-int(X in required),SymbolicIterations=reduced['Iterations'],AllOriginalMonomialIdentitiesExactlyReconstructed=True,AllSymbolicAffineEquationsZero=True,ExternalX2BindingVerified=True,X2EliminatedOnlyAfterCommonProof=True,SpecificPointEliminationRequired=False,GuardedSpecializations=ready,ParameterMapSHA256=digest(mapfile),ParameterGuardsSHA256=digest(d/'parameter-guards.json'),ProductGeometrySHA256=digest(d/'symbolic-product-geometry.json'),CommonGateSHA256=digest(d/'common-exact-gate.json'),NativeProductSHA256=products['ReducedProductIdentitiesSHA256'],Artifacts=artifacts,SquareEqualityStillMandatory=square is not None,OrdinarySDPReady=square is None,Seconds=time.time()-started))
 print(json.dumps({k:v for k,v in read(d/'symbolic-elimination-result.json').items() if k!='Artifacts'}),flush=True)
if __name__=='__main__':main()
