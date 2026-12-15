"""Certify direct homogeneous Ward projection modulo all retained contacts."""
import json,os,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def main():
 from high_ward_homogeneous_project import main as run,source_backend_hashes,sha
 cfg=read(HERE/'general-task.json');row_proof=None
 if cfg.get('RequireProbeLookupBenchmark'):
  lookup=read(H/'general-probe-lookup-benchmark-v1-complete/result.json')
  assert lookup['Passed'] and lookup['ExactCharacteristicZeroCoefficientVectorsEqual'] and lookup['ModularCoefficientVectorsEqual']
  assert lookup['SourceSHA256']==source_backend_hashes() and cfg['ProbeLookupEnabled']
 if cfg.get('RequireSelectedRowBenchmark'):
  row_proof=read(H/'general-selected-row-benchmark-v1-complete/result.json')
  assert row_proof['Passed'] and row_proof['ExactCharacteristicZeroCoefficientVectorsEqual'] and row_proof['ModularCoefficientVectorsEqual']
  assert row_proof['SourceSHA256']==source_backend_hashes()
 run();result=read(S/'result.json');new=read(S/'raw-real-ward-rows.json');oldpath=H/'general-singlet-boundary-project-v3-complete/raw-real-ward-rows.json';old=read(oldpath)
 from high_ward_zero_scalar import certified_zero_scalar_grade
 zero=certified_zero_scalar_grade(Path(os.environ['WARD_DATA_ROOT']),[8,1,0]);assert zero is not None
 result['ExactZeroCharacter810Certificate']=zero
 if row_proof is not None:
  result['SelectedMultiplicityRowsGatePassed']=True
  result['SelectedRowBenchmarkSHA256']=sha(H/'general-selected-row-benchmark-v1-complete/result.json')
 if cfg.get('RequireProbeLookupBenchmark'):
  result['ProbeLookupBenchmarkPassed']=True
  result['ProbeLookupBenchmarkSHA256']=sha(H/'general-probe-lookup-benchmark-v1-complete/result.json')
 if result.get('RHSScreeningEnabled'):
  from high_ward_screened_native_gate import regression
  native=regression();assert native['Passed'];(S/'native-screening-regression.json').write_text(json.dumps(native,indent=2))
  result['NativeScreeningRegressionPassed']=True
 assert result['Passed'] and new['SourceGrade']==[2,3,1] and len(old['Rows'])==len(new['Rows'])==24
 import ward_auxiliary as A
 from high_ward_native_q2 import activate
 activate(A)
 from high_ward_project_p4 import certify_increment
 from high_ward_shared_restriction import reduce_rows
 differences=[]
 for first,second in zip(new['Rows'],old['Rows']):
  row={j:A.parse(q) for j,q in first};A.axpy(row,{j:A.parse(q) for j,q in second},(-A.ONE[0],-A.ONE[1]))
  differences.append([[j,[str(x) for x in q]] for j,q in sorted(row.items())])
 certificate=certify_increment(differences);assert certificate['Passed'] and certificate['CurrentHiddenGaugeDirectionsAnnihilated']
 basis=[];inputs=[]
 for path in [H/'general-stageA-rank-join-v1-complete/incremental-affine-equalities.json',H/'general-parallel-boundary-rank-v1-complete/combined-boundary-basis.json',H/'general-lower-contact-rank-v1-complete/combined-boundary-basis.json']:
  data=read(path);assert data['Passed'];basis.extend({j:A.parse(q) for j,q in row} for row in data['Rows']);inputs.append(dict(Path=str(path),SHA256=sha(path)))
 basis=sorted(basis,key=min);assert len(basis)==1311
 for row in certificate['RestrictedNewRows']:assert not reduce_rows({j:A.parse(q) for j,q in row},basis,A),'A contact remainder is not covered by the enforced lower Ward span'
 result.update(WholeSourceProjectionPassed=True,All24OriginalProductSourceContactResidualsReplayed=True,EnforcedPriorRank=2623,
   SourceSHA256=source_backend_hashes(),PriorBasisInputs=inputs,OriginalRawRowsSHA256=sha(oldpath),NoNewPhysicalEqualityClaim=True)
 (S/'contact-equivalence-proof.json').write_text(json.dumps(dict(Passed=True,RestrictedDifferenceCertificate=certificate,AllRowsReducedExactlyToZero=True,PriorBasisInputs=inputs)))
 (S/'result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
