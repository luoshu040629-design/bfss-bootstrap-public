"""Embed the 77 previously admitted auxiliary functions in the complete chart."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_aux_slice_plan import plan
 from high_ward_aux_embedding import hermitian_values
 from high_ward_q4_linear import solve_columns,rows_from_columns,faithful
 from flint import nmod_mat,ctx
 try:ctx.threads=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
 except (AttributeError,TypeError):pass
 core,metas,basis,info=plan(R,H);Q=core.Q
 assert read(H/'aux-slice-dispatch-result-v1.json')['Passed']
 new={};inputs=[]
 for shard in range(1,9):
  root=H/('general-aux-slice-s'+str(shard).zfill(2)+'-v1-complete');receipt=read(root/'result.json')
  assert receipt['Passed'] and receipt['InputFingerprint']==info['Fingerprint']
  for i in receipt['Completed']:
   path=root/('probe-'+str(i).zfill(3)+'.json');d=read(path)
   assert d['Passed'] and d['Index']==i and d['Monomial']==[[62],[],info['Probes'][i]] and i not in new
   new[i]=[Q.parse(q) for q in d['Coefficients']];assert len(new[i])==131
   inputs.append(dict(Path=str(path),SHA256=sha(path)))
 assert set(new)==set(range(len(info['Probes'])))
 oldroot=H/'general-aux-old-slice-v1-complete';receipt=read(oldroot/'result.json')
 assert receipt['Passed'] and receipt['InputFingerprint']==info['Fingerprint'] and receipt['AllLegacyBinaryHashesVerified']
 direct=[]
 for j in range(98):
  path=oldroot/('operator-'+str(j).zfill(3)+'.json');d=read(path)
  assert d['Passed'] and d['Operator']==j and d['BinarySHA256']==metas[j]['BinarySHA256']
  assert d['OriginalOperatorSHA256']==metas[j]['OriginalOperatorSHA256']
  direct.append({i:Q.parse(q) for i,q in d['Values']});inputs.append(dict(Path=str(path),SHA256=sha(path)))
 where={tuple(fs):i for i,fs in enumerate(info['Probes'])};adjoint=[]
 for i,fs in enumerate(info['Probes']):
  before,unused=core.adjoint_monomial(tuple(fs));target,phase=core.adjoint_monomial(before)
  assert target==tuple(fs);adjoint.append((where[before],phase))
 all_old=hermitian_values(direct,adjoint,range(len(new)),Q)
 selected_old=info['OldBasisFunctionIndices'];oldvalues=[[row[j] for j in selected_old] for row in all_old]
 prime=basis['Prime'];r2=basis['SquareRoot2'];ip=basis['ImaginaryRoot']
 def embed(q):
  total=0
  for a,factor in zip(q,[1,r2,ip,r2*ip]):
   assert a.denominator%prime;total+=a.numerator*pow(a.denominator,prime-2,prime)*factor
  return int(total%prime)
 progress('selecting-complete-auxiliary-X-slice-minor',Probes=len(new),Dimension=131)
 matrix=[new[i] for i in range(len(new))]
 finite=nmod_mat([[embed(q) for q in row] for row in matrix],prime)
 reduced,rank=finite.transpose().rref()
 assert rank==131,'The shared slice probes do not yet determine the complete auxiliary chart; no direction may be dropped'
 selected=[next(j for j in range(len(new)) if reduced[i,j]) for i in range(131)]
 det=int(nmod_mat([[embed(q) for q in matrix[i]] for i in selected],prime).det());assert det
 progress('exact-old-auxiliary-embedding-coordinate-solve',Dimension=131,Functions=77)
 complex_columns,proof=solve_columns([matrix[i] for i in selected],rows_from_columns([oldvalues[i] for i in selected]),Q)
 progress('independent-complete-slice-coefficient-replay',Probes=len(new)-131,Functions=77)
 assert faithful(matrix)*faithful(rows_from_columns(complex_columns))==faithful(oldvalues)
 realpath=H/'general-aux-realify-v1-complete/auxiliary-real-basis.json';reality=read(realpath)
 assert reality['Passed'] and reality['ComplexBasisSHA256']==info['CompleteAuxiliaryBasisSHA256']
 hcols=[[Q.parse(q) for q in col] for col in reality['HermitianBasisColumnsInComplexBasis']]
 real_columns,realproof=solve_columns(rows_from_columns(hcols),complex_columns,Q)
 assert all(not q[2] and not q[3] for col in real_columns for q in col),'Physical Hermitian functions need real chart coordinates'
 finite_real=nmod_mat([[embed(q) for q in row] for row in rows_from_columns(real_columns)],prime)
 rr,real_rank=finite_real.rref();assert real_rank==77
 oldpath=R/'full-generation-20261130/real-auxiliary-span/candidate-span.json';old=read(oldpath)
 relation=[[Q.parse(old['CandidateCoefficients'][j][i]) for j in range(196)] for i in range(77)]
 progress('replaying-all-legacy-auxiliary-span-relations',Functions=196,Probes=len(new))
 assert faithful(oldvalues)*faithful(relation)==faithful(all_old)
 save('old-auxiliary-functions-in-complete-real-chart.json',dict(Passed=True,InputFingerprint=info['Fingerprint'],
    OldBasisFunctionIndices=selected_old,OldRealDimension=77,CompleteRealDimension=131,
    Columns=[[[str(q[0]),str(q[1])] for q in col] for col in real_columns],
    CompleteAuxiliaryBasisSHA256=info['CompleteAuxiliaryBasisSHA256'],CompleteRealChartSHA256=sha(realpath),
    OldCandidateSHA256=sha(oldpath),OldExactSpanProofSHA256=info['OldExactSpanProofSHA256'],Inputs=inputs,
    SliceMinor=dict(Prime=prime,SelectedProbeIndices=selected,NonzeroDeterminant=det),
    ExactComplexSolve=proof,ExactHermitianCoordinateSolve=realproof,
    AllExtraSliceCoefficientsReplayed=True,AllLegacySpanRelationsReplayedOnSlice=True,
    OldCoupledWardRowsStillRequireSubstitution=True,AuxiliaryVariablesSetToZero=False))
 save('result.json',dict(Passed=True,OldRealAuxiliaryDimension=77,CompleteRealAuxiliaryDimension=131,
    OldAuxiliaryFunctionCoordinatesEmbedded=True,IndependentAdditionalCoefficientChecks=(len(new)-131)*77,
    LegacySpanRelationCoefficientChecks=len(new)*196,OldAuxiliarySpanEmbeddingRank=real_rank,
    AllEmbeddedChartCoefficientsReal=True,SliceMinorExactDimension=131,
    EmbeddingSHA256=sha(S/'old-auxiliary-functions-in-complete-real-chart.json'),
    OldAdmittedCouplingsEmbedded=False,JointAuxiliaryEliminationComplete=False,
    IndependentFullJBackendComparisonStillRequired=info['IndependentFullJBackendComparisonStillRequired'],
    NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
