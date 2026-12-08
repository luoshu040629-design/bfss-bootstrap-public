"""Assemble retained exact Ward coefficients and eliminate auxiliary moments.

This is a coefficient assembly and a reversible equality projection, not a
claim that the PBW spanning argument or physical domain has been certified.
For each Hermitian auxiliary function, B_j(z)+C_j a=0. A proved identity
minor gives C_basis=I, hence a=-B_basis(z) and B-C B_basis=0 exactly.
"""
import datetime,gzip,hashlib,json,os,time,traceback
from pathlib import Path
from flint import fmpq
R=Path(__file__).resolve().parent;D=R/'full-generation-20261130';P=D/'global-Ward';P.mkdir(exist_ok=True);started=time.monotonic()
ZERO=(fmpq(0),fmpq(0))
def read(p):return json.loads(p.read_text())
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(n,d):
 p=P/n;t=p.with_name(p.name+'.%d.tmp'%os.getpid());t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def report(s,**kw):save('assembly-progress.json',dict(Stage=s,Time=datetime.datetime.now().isoformat(),JobID=os.environ.get('SLURM_JOB_ID'),Seconds=time.monotonic()-started,**kw))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def mul(a,b):return (a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def accumulate(row,k,z):
 v=add(row.get(k,ZERO),z)
 if any(v):row[k]=v
 else:row.pop(k,None)
def serial(row):return [[k,[str(q) for q in z]] for k,z in sorted(row.items())]
def encoding(d):return json.dumps(d,separators=(',',':')).encode()
try:
 cfg=read(D/'global-Ward-assembly-config.json')
 for n,h in cfg['Sources'].items():assert sha(R/n)==h,n
 for n,h in cfg['Inputs'].items():assert sha(R/n)==h,n
 span=read(D/'real-auxiliary-span/exact-span-result.json');assert span['Passed'] and span['ExactRankEstablished'] and span['AllPolynomialRelationsVerified']
 candidate=read(R/span['CandidatePath']);assert sha(R/span['CandidatePath'])==span['CandidateSHA256']
 basis=candidate['BasisFunctionIndices'];other=candidate['NonbasisFunctionIndices'];assert len(basis)==77 and len(other)==119 and sorted(basis+other)==list(range(196))
 assert len(span['RelationProofs'])==119
 for proof in span['RelationProofs']:
  path=D/'real-auxiliary-span'/('relation-%03d.result.json'%proof['Function']);assert sha(path)==proof['SHA256'];d=read(path)
  assert d['Passed'] and d['AllMonomialsIncluded'] and d['NonzeroResidualMonomials']==0 and d['CandidateSHA256']==span['CandidateSHA256']
 for n in cfg['BackendComparisons']:
  d=read(R/n);assert d['Passed'] and d['CompleteOperatorEquality'],n
 index=read(D/'assembled-gram-ward-index.json');ward=read(R/'complete-row-contained-ward-column-index.json');assert index['Passed'] and ward['Passed'] and ward['CompleteRowContainedWardColumnAssembly']
 assert sha(R/'complete-row-contained-ward-column-index.json')==index['RowContainedWardSHA256'];n=index['RealMoments'];assert n==6654
 assert candidate['AuxiliaryGrade'] not in [c['Grade'] for c in index['Cases']], 'auxiliary coordinates must be absent from every retained Gram grade'
 compact=read(D/'compact-operator-index.json');assert compact['Passed'] and compact['Artifacts']==candidate['Sources'] and sha(D/'compact-operator-index.json')==candidate['CompactIndexSHA256']
 labels=[(r['Family'],r['Row']) for r in candidate['Sources']];assert len(set(labels))==98
 label_index={label:j for j,label in enumerate(labels)};b=[{} for _ in range(196)]
 def include(label,entries):
  j=label_index[tuple(label)]
  for k,z in entries:
   assert 0<=k<n and len(z)==4;q=tuple(fmpq(v) for v in z)
   accumulate(b[2*j],k,q[:2]);accumulate(b[2*j+1],k,q[2:])
 report('assembling-exceptional-real-Ward-equations',Operators=98,AuxiliaryCoordinates=77)
 for tag in ['0-2-4','4-0-4']:
  d=read(D/'exception-H-projection'/(tag+'.coefficients.json'));assert d['Passed'] and d['Operators']==4
  for j,entries in enumerate(d['SharedRealCoefficients']):include(('H',j),entries)
 gj=read(D/'exception-bosonic-projection/shared-real-coordinates.json');assert gj['Passed'] and len(gj['Rows'])==94
 for row in gj['Rows']:include((row['Operator']['Family'],row['Operator']['Row']),row['Entries'])
 contacts=read(D/'exception-contact-projection/shared-real-contacts.json');assert contacts['Passed'] and contacts['AllOriginalContactCoefficientsExactlyReplayed'] and contacts['CompactIndexSHA256']==candidate['CompactIndexSHA256']
 for group in contacts['Grades']:
  assert len(group['Rows'])==98
  for row in group['Rows']:include((row['Operator']['Family'],row['Operator']['Row']),row['Entries'])
 coefficients=[]
 for row in candidate['CandidateCoefficients']:
  out=[]
  for z in row:
   q=tuple(fmpq(v) for v in z);assert q[2:]==ZERO;out.append(q[:2])
  coefficients.append(out)
 for i,j in enumerate(basis):assert coefficients[j]==[(fmpq(int(i==k)),fmpq(0)) for k in range(77)]
 backmap=[{k:neg(z) for k,z in b[j].items()} for j in basis];residual=[]
 for j in range(196):
  row=dict(b[j])
  for c,aux in zip(coefficients[j],backmap):
   if any(c):
    for k,z in aux.items():accumulate(row,k,mul(c,z))
  residual.append(row)
 assert all(not residual[j] for j in basis)
 # A second row-combination order independently checks the exact projection.
 for j in other:
  rhs={}
  for c,bi in zip(coefficients[j],basis):
   if any(c):
    for k,z in b[bi].items():accumulate(rhs,k,mul(c,z))
  for k,z in residual[j].items():accumulate(rhs,k,z)
  assert rhs==b[j],('exact auxiliary back-substitution',j)
 exception=dict(Passed=True,CoefficientField='Q(sqrt(2))',GlobalRealMoments=n,OriginalComplexOperators=[dict(Family=f,Row=j) for f,j in labels],OriginalRealGramTerms=[serial(row) for row in b],BasisFunctions=basis,AuxiliaryBackmap=[serial(row) for row in backmap],ProjectedFunctions=other,ProjectedRows=[serial(residual[j]) for j in other],IndependentAuxiliaryCoordinates=77,AuxiliaryVariablesEliminatedExactly=True,All196OriginalRealEquationsBackSubstituted=True,AuxiliaryGramSupportAbsent=True,AuxiliarySpanSHA256=sha(D/'real-auxiliary-span/exact-span-result.json'),CandidateSHA256=span['CandidateSHA256'],QuantumSpanningCertificationPending=True,DomainAdmissionPending=True)
 save('exceptional-projected-equalities.json',exception)
 extra=[[] for _ in range(n)];base_rows=2*ward['EquationRows'];total_rows=base_rows+len(other)
 for j,function in enumerate(other):
  for k,z in residual[function].items():extra[k].append([base_rows+j,[str(q) for q in z]])
 globalcases={tuple(c['Grade']):c for c in index['Cases']};groups={}
 for case in ward['Cases']:
  g=globalcases[tuple(case['Grade'])];assert g['RealMoments']==case['RealMoments'];groups.setdefault(case['Path'],[]).append((case,g))
 header=dict(Type='header',RealCoordinates=n,EquationRows=total_rows,RowContainedComplexRows=ward['EquationRows'],ExceptionalProjectedRows=len(other),CoefficientField='Q(sqrt(2))',CoefficientConvention='a+b*sqrt(2); one scalar equation, not two radical-part constraints',Homogeneous=True,VacuumNormalizationStillRequired=True,InputHashes=cfg['Inputs'],ExceptionProjectionSHA256=sha(P/'exceptional-projected-equalities.json'))
 destination=P/'retained-real-Ward-columns.jsonl.gz';temp=destination.with_suffix('.tmp');hashes={};nnz=0;source_nnz=0;row_descriptors=None
 with gzip.open(temp,'wb',compresslevel=2) as output:
  output.write(encoding(header)+b'\n')
  for path,cases in groups.items():
   h=cases[0][0]['OutputSHA256'];assert sha(R/path)==h and all(c['OutputSHA256']==h for c,g in cases);d=read(R/path)
   rowhash=hashlib.sha256(json.dumps(d['Rows'],sort_keys=True,separators=(',',':')).encode()).hexdigest();assert rowhash==ward['EquationRowOrderSHA256']
   if row_descriptors is None:row_descriptors=d['Rows'];save('row-descriptors.json',dict(ComplexRowDescriptors=row_descriptors,RealRows='row 2*j = Re(complex row j); row 2*j+1 = Im(complex row j)',ExceptionalFunctionIndices=other,ExceptionRowOffset=base_rows))
   for case,g in cases:
    for local,sourcecol in enumerate(case['ColumnIndices']):
     col=g['CoordinateOffset']+local;assert col not in hashes;entries=[];source_nnz+=len(d['Columns'][sourcecol])
     for ri,q in d['Columns'][sourcecol]:
      assert 0<=ri<ward['EquationRows'] and len(q)==4
      for parity in range(2):
       z=tuple(fmpq(v) for v in q[2*parity:2*parity+2])
       if any(z):entries.append([2*ri+parity,[str(v) for v in z]])
     entries.extend(extra[col]);assert [x[0] for x in entries]==sorted(set(x[0] for x in entries));record=dict(Type='column',Column=col,Entries=entries);raw=encoding(record);hashes[col]=hashlib.sha256(raw).hexdigest();nnz+=len(entries);output.write(raw+b'\n')
    report('assembling-shared-real-Ward-columns',Grade=case['Grade'],Columns=len(hashes),ExpectedColumns=n,RealNonzeroCoefficients=nnz)
   del d
 assert set(hashes)==set(range(n)) and source_nnz==ward['NonzeroCoefficients']
 report('independent-serialized-column-replay',Columns=n,RealNonzeroCoefficients=nnz)
 seen=set();replayed=0
 with gzip.open(temp,'rb') as f:
  assert json.loads(next(f))==header
  for line in f:
   rec=json.loads(line);col=rec['Column'];assert col not in seen and hashlib.sha256(encoding(rec)).hexdigest()==hashes[col];seen.add(col);replayed+=len(rec['Entries'])
 assert seen==set(range(n)) and replayed==nnz;temp.replace(destination)
 result=dict(Passed=True,RealCoordinates=n,IndependentAuxiliaryCoordinatesEliminated=77,OriginalComplexWardRows=ward['EquationRows']+98,RealRowsBeforeAuxiliaryElimination=base_rows+196,RealRowsAfterAuxiliaryElimination=total_rows,NonzeroProjectedExceptionalRows=sum(bool(residual[j]) for j in other),RealNonzeroCoefficients=nnz,AllRetainedCoefficientColumnsReplayed=True,AllExceptionalOriginalEquationsBackSubstituted=True,CoefficientField='Q(sqrt(2))',Path=str(destination.relative_to(R)),SHA256=sha(destination),ExceptionProjectionPath=str((P/'exceptional-projected-equalities.json').relative_to(R)),ExceptionProjectionSHA256=sha(P/'exceptional-projected-equalities.json'),ReadyForModularRankOfRetainedSystem=True,FullWardCompletenessCertified=False,QuantumSpanningCertificationPending=True,DomainAdmissionPending=True,IndependentEqualityRank=None,SDPStarted=False,Seconds=time.monotonic()-started)
 save('assembly-result.json',result);report('retained-Ward-coefficient-assembly-complete',RealCoordinates=n,EquationRows=total_rows);print(json.dumps(result))
except Exception:
 save('assembly-error.json',dict(Passed=False,Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
