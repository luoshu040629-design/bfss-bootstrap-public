"""Certify a cheap complete source basis before enabling contact-free pruning."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import nmod_mat
 from finite_field import sqrt_mod
 from high_ward_source_pruning import admission
 cfg=read(HERE/'general-task.json') if (HERE/'general-task.json').is_file() else {}
 path=H/cfg.get('PlanRoot','general-leading-source-plan-v1-complete')/'leading-source-plan.json';plan=read(path)
 rows={};inputs=[];gates=[]
 for label in cfg.get('ShardLabels',['general-leading-source-s'+str(shard).zfill(2)+'-v1' for shard in range(1,5)]):
  root=H/(label+'-complete');receipt=read(root/'result.json')
  assert receipt['Passed'] and receipt['PlanSHA256']==sha(path)
  for record in receipt['Completed']:
   i=record['Index'];p=root/('probe-'+str(i).zfill(3)+'.json');d=read(p)
   assert d['Passed'] and i not in rows;rows[i]=dict(d['Rows']);inputs.append(dict(Path=str(p),SHA256=sha(p)))
   if d['ExactReferenceGate']:gates.append(d['ExactReferenceGate'])
 assert set(rows)==set(range(len(plan['Probes']))) and gates
 p=plan['Prime'];n=len(plan['CandidateColumns']);a=nmod_mat([[rows[i].get(j,0) for j in range(n)] for i in range(len(rows))],p)
 reduced,rank=a.rref();assert rank<=plan['CharacterDimension'],'Source components exceed the certified character upper bound'
 columns=[next(j for j in range(n) if reduced[i,j]) for i in range(rank)]
 transposed,r=a.transpose().rref();assert r==rank
 probes=[next(j for j in range(len(rows)) if transposed[i,j]) for i in range(rank)]
 determinant=int(nmod_mat([[rows[i].get(j,0) for j in columns] for i in probes],p).det());assert determinant
 proof=admission(tuple(plan.get('LeftGrade',[5,0,0])),tuple(plan.get('RightGrade',[3,0,1])),rank,plan['CharacterDimension'])
 selected=[dict(**plan['CandidateColumns'][j],Channel=plan['Channels'][plan['CandidateColumns'][j]['ChannelIndex']]['Channel']) for j in columns]
 data=dict(Passed=True,Grade=plan['Grade'],Admission=proof,SelectedSources=selected,
   NonzeroMinor=dict(Prime=p,Root2=sqrt_mod(2,p),ImaginaryRoot=sqrt_mod(-1,p),ProbeIndices=probes,ColumnIndices=columns,Determinant=determinant),
   PlanSHA256=sha(path),InputFiles=inputs,ExactModelCoefficientGates=gates,
   CharacterUpperBound=plan['CharacterDimension'],OriginalSourceProducts=plan['OriginalProducts'],
   AllCandidatesAreAuditedCovariantSpinorSources=True,NoNonpivotZeroAssumption=True,
   NoContactLowerWardAssumptionNeeded=proof['ContactsStrictlyAbsent'],UnselectedContactResidualsMustBeRetained=not proof['ContactsStrictlyAbsent'],MissingCGsNotSetToZero=True,
   PhysicalDomainAdmissionUnchanged=True,NoWardEqualityRankClaim=True)
 (S/'selected-source-basis.json').write_text(json.dumps(data,separators=(',',':')))
 (S/'result.json').write_text(json.dumps(dict(Passed=True,Grade=plan['Grade'],ScreenedCandidateProducts=n,IndependentSources=rank,
   CharacterTarget=plan['CharacterDimension'],OriginalProducts=plan['OriginalProducts'],SourcePruningCertified=proof['SourcePruningCertified'],
   CompleteLeadingSourceBasis=proof['CompleteLeadingSourceBasis'],ContactsStrictlyAbsent=proof['ContactsStrictlyAbsent'],
   NeedAdaptiveExpansion=rank<plan['CharacterDimension'],SelectedBasisSHA256=sha(S/'selected-source-basis.json'),
   WardRowsActuallyProjected=False,NewSDPStarted=False)))
if __name__=='__main__':main()
