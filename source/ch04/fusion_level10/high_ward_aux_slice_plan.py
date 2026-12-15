"""A shared physical-X slice for embedding old auxiliary coupling functions.

The slice supplies coefficient functionals, not new physical constraints.
Only a nonzero 131-square minor may establish that it determines the
complete auxiliary chart; sampled zeros never remove auxiliary directions.
"""
import hashlib,importlib.util,json,random
from pathlib import Path
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def plan(root,home):
 root=Path(root);home=Path(home);d=root/'full-generation-20261130'
 cfg=read(d/'real-auxiliary-span-config.json')
 for name,digest in cfg['Sources'].items():assert sha(root/name)==digest
 spec=importlib.util.spec_from_file_location('high_ward_old_auxiliary_core',root/'compact-auxiliary-core-20261130.py')
 core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)
 proof=read(d/'real-auxiliary-span/exact-span-result.json');assert proof['Passed'] and proof['ExactRankEstablished'] and proof['AllPolynomialRelationsVerified']
 oldpath=d/'real-auxiliary-span/candidate-span.json';assert sha(oldpath)==proof['CandidateSHA256']
 old=read(oldpath);assert len(old['BasisFunctionIndices'])==77
 index=read(d/'compact-operator-index.json');assert index['Passed'] and sha(d/'compact-operator-index.json')==old['CompactIndexSHA256']
 records=index['Artifacts'];assert records==old['Sources'] and len(records)==98
 metas=[core.metadata(r) for r in records]
 features=set(tuple(fs) for meta in metas for fs in meta['FeatureMonomials'])
 ordered=[tuple(fs) for fs in old['SelectedMonomials']]
 rest=sorted(features-set(ordered));random.Random(13177062).shuffle(rest);ordered+=rest
 probes=[];seen=set()
 for fs in ordered:
  for item in [fs,core.adjoint_monomial(fs)[0]]:
   if item not in seen:seen.add(item);probes.append(item)
  if len(probes)>=512:break
 assert len(probes)>=262,'Insufficient independent candidate coefficient functionals; do not lower the target dimension'
 assert all(core.adjoint_monomial(fs)[0] in seen for fs in probes)
 basispath=home/'auxiliary-minor-v2-complete/auxiliary-minor.json';basis=read(basispath)
 assert basis['Passed'] and basis['CompleteComplexAuxiliarySpace'] and basis['Dimension']==131
 info=dict(Passed=True,SlicePhysicalXIndex=62,Probes=[list(fs) for fs in probes],
  CompleteAuxiliaryBasisSHA256=sha(basispath),OldCandidateSHA256=sha(oldpath),
  OldExactSpanProofSHA256=sha(d/'real-auxiliary-span/exact-span-result.json'),
  CompactIndexSHA256=sha(d/'compact-operator-index.json'),OldBasisFunctionIndices=old['BasisFunctionIndices'],
  IndependentFullJBackendComparisonStillRequired=proof['IndependentFullJBackendComparisonStillRequired'])
 info['Fingerprint']=hashlib.sha256(json.dumps(info,sort_keys=True).encode()).hexdigest()
 return core,metas,basis,info
