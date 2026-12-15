"""Project a fully replayed high Ward operator and certify its finite-rank increment.

Monomial-minor coordinates are solved over Q(i,sqrt(2)). Current repaired
Gram coefficients, including the low-degree chart, define the final rows.
No missing coordinate, Gram-null extension or auxiliary is fixed to zero.
"""
import gzip,hashlib,json,os,pickle,sys,time,traceback
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
D=R/'full-generation-20261130/contact-repair-v2';F=R/'finite-norm-sdp-20261204'
START=time.monotonic()
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
    return h.hexdigest()
def read(p):return json.loads(p.read_text())
def save(name,d):
    p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,indent=2));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))

class RestrictedUnpickler(pickle.Unpickler):
    def find_class(self,module,name):
        if (module,name)==('fractions','Fraction'):return Fraction
        raise pickle.UnpicklingError('Unexpected class in own coefficient checkpoint')

def summation_receipts(proof):
    for key in ['SummationReceipts','VerifiedSummationReceipts']:
        rows=proof.get(key)
        if isinstance(rows,list) and len(rows)==16 and all('File' in row for row in rows):return rows
    for key in ['PreviousValidation','PreviousPartValidation']:
        if isinstance(proof.get(key),dict):
            found=summation_receipts(proof[key])
            if found:return found
    return None

def current_coefficients(grade,minor,Q):
    index=read(D/'assembled-gram-ward-index.json');assert index['Passed'] and index['RealMoments']==6654
    case=next(c for c in index['Cases'] if c['Grade']==grade);m=case['RealMoments'];assert m==minor['Dimension']
    h=read(R/'hermitian-entry-maps'/('-'.join(map(str,grade))+'.json'))
    raw=read(R/h['SourceMap']);plan=read(R/'gram-contraction-plan.json');blocks={b['ID']:(i,b) for i,b in enumerate(plan['Blocks'])}
    locations=[]
    for selected in minor['SelectedOriginalEntries']:
        e=raw['Entries'][selected];bi,b=blocks[e['Block']]
        def find(prefix):return next(i for i,row in enumerate(b['Rows']) if row['SectorID']==e[prefix+'SectorID'] and row['SectorRow']==e[prefix+'SectorRow'])
        locations.append((bi,find('Left'),find('Right')))
    path=R/case['Path'];assert sha(path)==case['SHA256']
    values=[[Q.ZERO]*m for _ in locations]
    if case['Format']=='low-weight-real-quantum-coefficients':
        data=read(path);g=data['Groups'][case['GroupIndex']];assert g['Grade']==grade and g['RealMoments']==m
        positions={tuple(data['OriginalEntryOrder'][entry]):j for j,entry in enumerate(g['LeadingEntryIndices'])}
        for i,location in enumerate(locations):
            for j in range(m):values[i][j]=Q.parse(g['LeadingCoefficients'][j][positions[location]])
    else:
        assert case['Format']=='sparse-real-Gram-column-jsonl-gzip'
        with gzip.open(path,'rt') as stream:
            head=json.loads(next(stream));pos={tuple(location):i for i,location in enumerate(head['Locations'])}
            chosen={pos[location]:i for i,location in enumerate(locations)}
            for line in stream:
                col=json.loads(line);j=col['Column'];assert 0<=j<m
                for location,q in col['Entries']:
                    if location in chosen:values[chosen[location]][j]=Q.parse(q)
        assert [[Q.serial(q) for q in row] for row in values]==minor['SelectedEntryHermitianCoordinates'],'Current high-grade chart changed'
    return case['CoordinateOffset'],values,dict(Path=str(path),SHA256=case['SHA256'],Format=case['Format'])

def exact_solve(matrix,rhs,Q):
    sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
    from flint import fmpq,fmpq_mat
    n=len(matrix);left=fmpq_mat(4*n,4*n);right=fmpq_mat(4*n,1)
    for i,row in enumerate(matrix):
        for c,q in enumerate(rhs[i]):right[4*i+c,0]=fmpq(str(q))
        for j,q in enumerate(row):
            for u,a in enumerate(q):
                if not a:continue
                for v in range(4):
                    ip=u//2+v//2;rp=u%2+v%2;c=2*(ip%2)+rp%2
                    factor=(-1)**(ip//2)*2**(rp//2)
                    left[4*i+c,4*j+v]+=fmpq(str(a))*factor
    determinant=left.det();assert determinant
    solution=left.solve(right);assert left*solution==right
    out=[Q.parse([str(solution[4*i+c,0]) for c in range(4)]) for i in range(n)]
    for row,target in zip(matrix,rhs):
        z=Q.ZERO
        for a,b in zip(row,out):z=Q.add(z,Q.mul(a,b))
        assert z==target,'Characteristic-zero coefficient replay'
    return out,dict(FaithfulRationalOrder=4*n,ExactFaithfulDeterminant=str(determinant),AllRationalEquationsReplayed=True)

def certify_increment(rows):
    import ward_auxiliary as A
    elpath=D/'global-Ward/global-elimination-index.json';el=read(elpath)
    assert el['Passed'] and el['ExactRankCertified'] and el['IndependentEqualityRank']==1315
    raw=[{j:A.parse(q) for j,q in row if A.parse(q)!=A.ZERO} for row in rows]
    reduced=[dict(row) for row in raw];free=set(el['FreeOriginalCoordinates'])
    for component in el['Components']:
        path=R/component['Path'];assert sha(path)==component['SHA256']
        with gzip.open(path,'rt') as stream:
            next(stream)
            for line in stream:
                data=json.loads(line);coordinate=data['Coordinate']
                for row in reduced:
                    factor=row.pop(coordinate,A.ZERO)
                    if factor==A.ZERO:continue
                    back={j:A.parse(q) for j,q in data['Entries']};assert set(back)<=free
                    A.axpy(row,back,factor)
    assert all(set(row)<=free for row in reduced)
    fixedpath=F/'finite-ward-gap-physical-fixed-v1/result.json';fixed=read(fixedpath)
    assert fixed['Passed'] and fixed['AllOldPhysicalFreeCoordinatesUnchanged']
    group=fixed['Groups'][0];path=Path(group['KernelPath']);assert sha(path)==group['KernelSHA256']
    with gzip.open(path,'rt') as stream:vectors=json.load(stream)['Vectors']
    assert len(vectors)==3
    for row,original in zip(reduced,raw):
        for k,vector in enumerate(vectors):
            value=A.ZERO
            for j,q in vector:value=A.add(value,A.mul(original.get(j,A.ZERO),A.parse(q)))
            if value!=A.ZERO:row[6654+k]=value
    # Quotient directions must be checked before using the current physical
    # chart. A Ward row acting on a hidden extension needs joint elimination.
    finite=read(H.parent/'finite-norm-sdp-20261204/finite-moment-coordinates.json')
    safe=read(F/'finite-ward-sdp-v1/chart.json');gauge=[finite['Direction'],safe['GaugeDirection']]
    for row in raw:
        for vector in gauge:
            value=A.ZERO
            for j,q in vector:value=A.add(value,A.mul(row.get(j,A.ZERO),A.parse(q)))
            assert value==A.ZERO,'A hidden Gram-null direction requires joint auxiliary elimination'
    basis={};witnesses=[]
    for i,original in enumerate(reduced):
        row=dict(original);witness={i:A.ONE}
        for pivot,(old,combination) in basis.items():
            factor=row.get(pivot,A.ZERO)
            if factor!=A.ZERO:
                factor=(-factor[0],-factor[1]);A.axpy(row,old,factor);A.axpy(witness,combination,factor)
        if row:
            pivot=min(row);scale=A.inv(row[pivot]);row={j:A.mul(scale,q) for j,q in row.items()}
            witness={j:A.mul(scale,q) for j,q in witness.items()};basis[pivot]=(row,witness)
            replay={}
            for j,q in witness.items():A.axpy(replay,reduced[j],q)
            assert replay==row
            witnesses.append(dict(Pivot=pivot,NewRowCombination=[[j,[str(x) for x in q]] for j,q in witness.items()]))
    return dict(Passed=True,BaseFiniteOuterExactRank=1312,AdditionalIndependentEqualities=len(basis),
        AugmentedFiniteOuterExactRank=1312+len(basis),ExactNewRowCombinationWitnesses=witnesses,
        CurrentHiddenGaugeDirectionsAnnihilated=True,OldFullEliminationSHA256=sha(elpath),
        FixedFiniteKernelProofSHA256=sha(fixedpath),
        RestrictedNewRows=[[[j,[str(x) for x in q]] for j,q in sorted(row.items())] for row in reduced],
        NoAuxiliaryMomentSetToZero=True)

def main():
    S.mkdir(parents=True,exist_ok=True)
    from high_ward_frozen_sources import load_frozen_q_sources
    from high_ward_coefficient_oracle import CoefficientOracle
    kernel=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True));Q=kernel.legacy.S.Q
    from source.ch04.full_color_rotation import ward as W
    oracle=CoefficientOracle(kernel,W)
    original=read(H/'p4-parallel-submission-v2.json');source=Path(original['OutputRoot'])
    result=read(source/'result.json');path=source/'candidate.json.gz'
    assert result['Passed'] and result['ExactScalarInvariant'] and sha(path)==result['CandidateSHA256']
    minors={}
    for tag in ['240','132','020']:
        sub=read(H/('minor-'+tag+'-v1-submission.json'));root=Path(sub['OutputRoot'])
        rec=read(root/'result.json');assert rec['Passed'] and sha(root/'minor.json')==rec['MinorSHA256']
        minors[tag]=(root,rec,read(root/'minor.json'))
    targets={tuple(tuple(s) for s in row['Monomial']) for _,_,minor in minors.values() for row in minor['CoefficientRows']}
    poly={};holdouts={};holdout_counts={};parts=set();proofpath=result.get('DistributedInvarianceProof')
    if proofpath:
        proofpath=Path(proofpath);assert sha(proofpath)==result['DistributedInvarianceProofSHA256']
        certificate=read(proofpath);assert certificate['Passed'] and certificate['ExactScalarInvariant'] and certificate['AllSixSimpleRaisingOperatorsExactlyZero']
        packets=summation_receipts(certificate);assert packets and sum(r['File']['Terms'] for r in packets)==result['Terms']
        for rec in packets:
            p=Path(rec['File']['Path']);assert p.parent==proofpath.parent and sha(p)==rec['File']['SHA256']
            with gzip.open(p,'rb') as stream:data=RestrictedUnpickler(stream).load()
            assert len(data)==rec['File']['Terms']
            grades={tuple(g) for g in rec['Grades']};parts.update(grades)
            for mon in targets:
                if mon in data:poly[mon]=data[mon]
            needed={g for g in grades if holdout_counts.get(g,0)<16}
            if needed:
                for mon,q in data.items():
                    grade=tuple(map(len,mon))
                    if grade in needed and mon not in targets:
                        holdouts[mon]=q;holdout_counts[grade]=holdout_counts.get(grade,0)+1
                        if holdout_counts[grade]>=16:needed.remove(grade)
                        if not needed:break
            del data
    else:
        with gzip.open(path,'rt') as stream:candidate=json.load(stream)
        assert candidate['ExactScalarInvariant'] and candidate['MultiplierGrade']==[0,4,1]
        for mon,q in candidate['Polynomial']:
            mon=tuple(tuple(s) for s in mon);grade=tuple(map(len,mon));parts.add(grade);q=Q.parse(q)
            if mon in targets:poly[mon]=q
            elif holdout_counts.get(grade,0)<16:
                holdouts[mon]=q;holdout_counts[grade]=holdout_counts.get(grade,0)+1
    assert parts<=set([(2,4,0),(1,3,2),(0,2,0)]),'Unexpected scalar output grade must not be discarded'
    coordinates={};proofs=[]
    for grade in sorted(parts):
        tag=''.join(map(str,grade));root,receipt,minor=minors[tag];assert minor['Passed'] and tuple(minor['Grade'])==grade
        matrix=[[Q.parse(q) for q in row['Coefficients']] for row in minor['CoefficientRows']]
        monomials=[tuple(tuple(s) for s in row['Monomial']) for row in minor['CoefficientRows']]
        rhs=[poly.get(m,Q.ZERO) for m in monomials]
        progress('exact-coefficient-projection',Grade=grade,Dimension=minor['Dimension'])
        coefficients,proof=exact_solve(matrix,rhs,Q)
        offset,chart,chartproof=current_coefficients(list(grade),minor,Q)
        for j in range(minor['Dimension']):
            value=Q.ZERO
            for a,row in zip(coefficients,chart):value=Q.add(value,Q.mul(a,row[j]))
            if any(value):coordinates[offset+j]=value
        # Additional physical coefficient probes, independent of the selected
        # minor, catch implementation or provenance mismatches.
        h=read(R/'hermitian-entry-maps'/('-'.join(map(str,grade))+'.json'));raw=read(R/h['SourceMap'])
        blocks={b['ID']:b for b in read(R/'gram-contraction-plan.json')['Blocks']};ops=[]
        for entry in minor['SelectedOriginalEntries']:
            e=raw['Entries'][entry];block=blocks[e['Block']]
            def find(p):return next(row for row in block['Rows'] if row['SectorID']==e[p+'SectorID'] and row['SectorRow']==e[p+'SectorRow'])
            ops.append((block,find('Left'),find('Right')))
        tests=[m for m in holdouts if tuple(map(len,m))==grade][:16]
        for mon in tests:
            value=Q.ZERO
            for a,op in zip(coefficients,ops):
                if any(a):value=Q.add(value,Q.mul(a,oracle.leading_entry(*op,mon)))
            assert value==holdouts[mon],'Independent exact physical coefficient probe failed'
        proofs.append(dict(Grade=list(grade),Dimension=minor['Dimension'],MinorSHA256=receipt['MinorSHA256'],
            ExactSolution=proof,AdditionalExactCoefficientProbes=len(tests),CurrentChart=chartproof,
            FullPolynomialIdentityReason='both operands are scalar invariants in the character-certified space of dimension m; the exact nonzero coefficient minor is injective'))
    rows=[]
    for part in [0,2]:rows.append([[j,[str(v) for v in q[part:part+2]]] for j,q in sorted(coordinates.items()) if any(q[part:part+2])])
    save('raw-real-ward-rows.json',dict(Passed=True,CandidateSHA256=result['CandidateSHA256'],Rows=rows,
        Field='Q(sqrt(2)); radical parts remain coupled',RawCoordinates=6654,ProjectionProofs=proofs))
    progress('finite-equality-rank-comparison',Rows=sum(bool(row) for row in rows))
    rank=certify_increment(rows);save('rank-result.json',rank)
    final=dict(Passed=True,CandidateSHA256=result['CandidateSHA256'],RawMomentProjectionExact=True,
        AdditionalExactCoefficientProbes=sum(p['AdditionalExactCoefficientProbes'] for p in proofs),
        SourceFiniteNormUnderAdoptedTailModel=True,PhysicalDomainCertifiedUnconditionally=False,
        SourceGrowth='2',FiniteNormAssumptionsUnchanged=True,MultiplierGrade=[0,4,1],
        FiniteEqualityRankResult=rank,FullHighWardExtensionComplete=False,NewSDPStarted=False,
        Seconds=time.monotonic()-START)
    save('result.json',final);print(json.dumps(dict(Passed=True,AdditionalRank=rank['AdditionalIndependentEqualities'],Directory=str(S))),flush=True)
if __name__=='__main__':
    try:main()
    except Exception:
        if S.is_dir():save('error.json',dict(Error=traceback.format_exc()))
        raise
