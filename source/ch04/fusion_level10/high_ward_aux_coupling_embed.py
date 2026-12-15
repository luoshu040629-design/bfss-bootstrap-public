"""Preserve legacy coupled Ward rows in the complete real auxiliary chart.

This changes coordinates only. These rows remain separate from the finite
outer baseline until their domain admission and joint elimination pass.
The three released formal directions are never silently reimposed.
"""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 import ward_auxiliary as A
 from high_ward_native_q2 import activate
 regression=activate(A)
 root=H/'general-aux-embedding-v3-complete';receipt=read(root/'result.json');assert receipt['Passed']
 path=root/'old-auxiliary-functions-in-complete-real-chart.json';assert sha(path)==receipt['EmbeddingSHA256']
 embedding=read(path);assert embedding['Passed'] and embedding['OldRealDimension']==77 and embedding['CompleteRealDimension']==131
 oldpath=R/'full-generation-20261130/real-auxiliary-span/candidate-span.json';assert sha(oldpath)==embedding['OldCandidateSHA256']
 old=read(oldpath);selected=old['BasisFunctionIndices'];assert selected==embedding['OldBasisFunctionIndices']
 assemblypath=R/'full-generation-20261130/contact-repair-v2/global-Ward/assembly-result.json';assembly=read(assemblypath);assert assembly['Passed']
 exceptionpath=R/assembly['ExceptionProjectionPath'];assert sha(exceptionpath)==assembly['ExceptionProjectionSHA256']
 original=read(exceptionpath);assert original['Passed'] and original['BasisFunctions']==selected
 assert original['CandidateSHA256']==embedding['OldCandidateSHA256'] and original['GlobalRealMoments']==6654
 assert original['All196OriginalRealEquationsBackSubstituted']
 vectors=[{6654+i:A.parse(q) for i,q in enumerate(col) if A.parse(q)!=A.ZERO} for col in embedding['Columns']]
 assert len(vectors)==77 and all(set(row)<=set(range(6654,6785)) for row in vectors)
 coefficients=[]
 for row in old['CandidateCoefficients']:
  assert all(not A.F(q[2]) and not A.F(q[3]) for q in row)
  coefficients.append([A.parse(q[:2]) for q in row])
 rows=[]
 for j,raw in enumerate(original['OriginalRealGramTerms']):
  row={i:A.parse(q) for i,q in raw};assert set(row)<=set(range(6654))
  for c,vector in zip(coefficients[j],vectors):
   if c!=A.ZERO:A.axpy(row,vector,c)
  rows.append(row)
 assert len(rows)==196
 # Replay the original exact elimination identity in the new 131-column
 # chart, without choosing numerical values for any of the other directions.
 for j,expected in zip(original['ProjectedFunctions'],original['ProjectedRows']):
  row=dict(rows[j])
  for c,k in zip(coefficients[j],selected):
   if c!=A.ZERO:A.axpy(row,rows[k],(-c[0],-c[1]))
  assert all(k<6654 for k in row),'Every old auxiliary term must cancel as a whole'
  assert row=={i:A.parse(q) for i,q in expected},'The original projected identity changed under the coordinate embedding'
 for k,row in zip(selected,vectors):
  assert {i:q for i,q in rows[k].items() if i>=6654}==row
 save('legacy-coupled-ward-rows-in-complete-chart.json',dict(Passed=True,RealHermitianChart=True,
   Rows=[[[i,[str(q[0]),str(q[1])]] for i,q in sorted(row.items())] for row in rows],
   RetainedMomentCoordinates=6654,AuxiliaryCoordinates=list(range(6654,6785)),
   AuxiliaryRank=77,CompleteAuxiliaryDimension=131,AuxiliaryVariablesSetToZero=False,
   OldBasisFunctionIndices=selected,OriginalComplexOperators=original['OriginalComplexOperators'],
   Original119ProjectionIdentitiesReplayed=True,All196OldCoupledRowsPreserved=True,
   EmbeddingSHA256=sha(path),RepairedLegacyExceptionPath=str(exceptionpath),RepairedLegacyExceptionSHA256=sha(exceptionpath),
   CoupledRowsRequireJointDomainAdmission=True,IncludedInPhysicalSDP=False,
   Old1315FormalRankNotReimposed=True,TwoHiddenGramNullDirectionsNotFixed=True))
 save('result.json',dict(Passed=True,LegacyCouplingCoordinateEmbeddingComplete=True,
   LegacyRealCoupledRows=196,LegacyAuxiliaryRank=77,CompleteAuxiliaryDimension=131,
   OriginalProjectionIdentitiesReplayed=119,All196OldCoupledRowsPreserved=True,
   CoupledRowsSHA256=sha(S/'legacy-coupled-ward-rows-in-complete-chart.json'),NativeFieldRegression=regression,
   JointDomainAdmissionPending=True,JointAuxiliaryEliminationComplete=False,
   PhysicalDomainCertifiedUnconditionally=False,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
