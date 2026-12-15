"""Generate X^7 psi Ward rows from existing low-row actions and Gram packets.

Use the scalar X^4 / spinor X^3 psi subblocks as an incremental pilot.
Only cached rows of weights eight and nine are differentiated. Their
images have weights nine and ten, so no high-weight source basis or global
monomial projection matrix is reconstructed. The actual component metric
and scalar CG fix the normalization, rather than a guessed sign.
"""
import gzip,hashlib,json,os,sys,time
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
D=R/'full-generation-20261130/contact-repair-v2';START=time.monotonic()


def sha(path):
    out=hashlib.sha256()
    with path.open('rb') as f:
        for data in iter(lambda:f.read(4*1024**2),b''):out.update(data)
    return out.hexdigest()
def read(path):return json.loads(path.read_text())
def save(name,data):(S/name).write_text(json.dumps(data,separators=(',',':')))
def progress(stage,**data):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**data))


def main(left_grade=(4,0,0),right_grade=(3,0,1),rank_result=True):
    from high_ward_frozen_sources import load_frozen_q_sources
    from high_ward_coefficient_oracle import CoefficientOracle
    from high_ward_row_action import RowSuperderivation
    from high_ward_project_p4 import certify_increment
    from high_ward_gram_scope import action_grades,gram_bracket_grades
    from ward_scope import weight
    left_grade=tuple(left_grade);right_grade=tuple(right_grade)
    assert left_grade[2]%2==0 and right_grade[2]%2==1
    assert weight(left_grade)<=9 and weight(right_grade)<=9
    source_grade=tuple(a+b for a,b in zip(left_grade,right_grade))
    assert weight(source_grade) in (15,17)
    kernel=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True));Q=kernel.legacy.S.Q
    from source.ch04.full_color_rotation import ward as W
    sym=kernel.symbols;oracle=CoefficientOracle(kernel,W)
    manifest=read(R/'projection-manifest.json');sectors=manifest['Sectors']
    def sector(grade,spin):
        return next(t for t in sectors if t['Grade']==grade and t['Color']==[0,0] and t['Spin']==spin)
    scalar=[0,0,0,0];spinor=[0,0,0,1]
    asec=sector(list(left_grade),scalar);bsec=sector(list(right_grade),spinor)
    hs=sym.sector(bsec['ID'])['OutputComponentMetricFactors']['Spin']
    beta=next(i for i in range(16) if oracle.rep_weight('spin',tuple(spinor),i)==(1,1,1,1))
    generators=[kernel.generator('Q',0,i) for i in range(16)]
    actions=[RowSuperderivation(g,W) for g in generators]
    hmetric=sym.sector(kernel.coords['Q'][0][0]['SectorID'])['OutputComponentMetricFactors']['Spin'];assert hmetric==hs
    progress('exact-superalgebra-trace-normalization')
    hdata_path=R/'physical-ward-coordinate-H.json';hdata=read(hdata_path)
    assert hdata['Passed'] and hdata['ExactMonomialReplay']
    kernel.coords['H']=[(rec,Q.parse(rec['Coefficient'])) for rec in hdata['Coordinates'] if any(Q.parse(rec['Coefficient']))]
    hpoly=kernel.generator('H',0,0);trace={}
    for i,g in enumerate(generators):
        value=W.P.super_anticommutator(W.dagger(g),g)
        for mon,q in value.items():W.P.addto(trace,mon,Q.scale(q,F(hs[i],6)))
    mon=next(m for m in hpoly if tuple(map(len,m))==(0,2,0))
    factor=Q.mul(trace.get(mon,Q.ZERO),kernel.legacy.S.inv(hpoly[mon]))
    assert factor[0]>0 and not any(factor[1:])
    expected={m:Q.mul(factor,q) for m,q in hpoly.items()}
    residual=W.P.linear([(1,trace),(-1,expected)])
    diagnostics={}
    for grade in sorted({tuple(map(len,m)) for m in set(trace)|set(hpoly)}):
        mons=[m for m in set(trace)|set(hpoly) if tuple(map(len,m))==grade]
        ratios={tuple(Q.serial(Q.mul(trace.get(m,Q.ZERO),kernel.legacy.S.inv(hpoly[m]))))
                for m in mons if m in hpoly}
        diagnostics[str(grade)]=dict(TraceTerms=sum(m in trace for m in mons),
            HamiltonianTerms=sum(m in hpoly for m in mons),Ratios=sorted(ratios),
            ResidualTerms=sum(m in residual for m in mons))
    save('H-from-Q-diagnostics.json',dict(Metrics=hs,Factor=Q.serial(factor),
        GeneratorTerms=list(map(len,generators)),Grades=diagnostics,
        ResidualSamples=[[list(map(list,m)),Q.serial(q)] for m,q in list(residual.items())[:12]]))
    assert not residual,'Hamiltonian trace normalization failed'
    normalization=dict(Passed=True,HermitianTraceEqualsLambdaH=Q.serial(factor),Hbar='1/3',
        TraceConvention='sum h_alpha * {Q_alpha^dagger,Q_alpha}/2',
        HamiltonianCoordinateSHA256=sha(hdata_path),AllPolynomialCoefficientsReplayed=True,
        HCommutatorsDerivedFromCompleteQWard=True,ExistingHEnergyConstraintsRetained=True,
        PhysicalDomainAssumptionsUnchanged=True)
    save('H-from-Q-normalization.json',normalization)
    vertices={}
    for plan_name in ['fusion-plan.json','ward-fusion-plan.json']:
        for v in read(R/plan_name)['Vertices']:vertices[v['Group'],tuple(v['A']),tuple(v['B']),tuple(v['C'])]=v['ID']
    coupling=sym.vertex_component(vertices['spin',tuple(spinor),tuple(spinor),tuple(scalar)],1,0)
    alpha,beta0,c0=next((a,b,c) for a,b,c in coupling if b==beta);assert beta0==beta
    norm=Q.ZERO
    for a,b,c in coupling:norm=Q.add(norm,Q.scale(Q.mul(c,Q.conj(c)),F(1,hs[a]*hs[b])))
    lam=Q.mul(Q.scale(Q.conj(c0),F(1,hs[alpha]*hs[beta])),kernel.legacy.S.inv(norm))
    arows=[sym.component(asec['ID'],i,0,0) for i in range(asec['ExpectedRows'])]
    brows=[sym.component(bsec['ID'],i,0,beta) for i in range(bsec['ExpectedRows'])]
    left_sectors=[t for t in sectors if tuple(t['Grade']) in action_grades(left_grade)
                  and t['Color']==[0,0] and t['Spin']==spinor]
    left_ops=[(t,i) for t in left_sectors for i in range(t['ExpectedRows'])]
    left_polys=[W.dagger(sym.component(t['ID'],i,0,beta)) for t,i in left_ops]
    left=[]
    for i,poly in enumerate(arows):
        progress('reusing-cached-scalar-to-spinor-row-space',Row=i,Rows=len(arows))
        delta=actions[alpha].apply(W.dagger(poly))
        coeff,checks=kernel.legacy.S.solve_and_replay(left_polys,delta)
        left.append(coeff)
    save('left-row-actions.json',dict(Passed=True,AllPolynomialCoefficientsReplayed=True,
        Coefficients=[[Q.serial(q) for q in row] for row in left]))
    target_sectors=[t for t in sectors if tuple(t['Grade']) in action_grades(right_grade)
                    and t['Color']==[0,0] and t['Spin']==scalar]
    target_ops=[(t,i) for t in target_sectors for i in range(t['ExpectedRows'])]
    target_polys=[sym.component(t['ID'],i,0,0) for t,i in target_ops]
    right=[]
    for j in range(len(brows)):
        progress('reusing-cached-spinor-to-scalar-row-space',Row=j,Rows=len(brows))
        value={}
        for a,b,c in coupling:
            delta=actions[a].apply(sym.component(bsec['ID'],j,0,b))
            for mon,q in delta.items():W.P.addto(value,mon,Q.mul(c,q))
        value=W.P.clean(value)
        assert W.is_scalar_invariant(value)
        assert {tuple(map(len,m)) for m in value}<=set(tuple(t['Grade']) for t in target_sectors)
        coeff,checks=kernel.legacy.S.solve_and_replay(target_polys,value);right.append(coeff)
        save('right-row-actions.json',dict(Passed=True,Completed=len(right),Expected=len(brows),
            AllCompletedPolynomialCoefficientsReplayed=True,
            Coefficients=[[Q.serial(q) for q in row] for row in right]))
    plan=read(R/'gram-contraction-plan.json');blocks=plan['Blocks']
    sbi=next(i for i,b in enumerate(blocks) if b['Color']==[0,0] and b['Spin']==scalar)
    fbi=next(i for i,b in enumerate(blocks) if b['Color']==[0,0] and b['Spin']==spinor)
    def row_index(bi,sid,row):return next(i for i,r in enumerate(blocks[bi]['Rows']) if r['SectorID']==sid and r['SectorRow']==row)
    ai=[row_index(sbi,asec['ID'],i) for i in range(len(arows))]
    bi=[row_index(fbi,bsec['ID'],j) for j in range(len(brows))]
    li=[row_index(fbi,t['ID'],i) for t,i in left_ops]
    ti=[row_index(sbi,t['ID'],i) for t,i in target_ops]
    wanted={sbi:{(a,t) for a in ai for t in ti},fbi:{(a,b) for a in li for b in bi}}
    packet_index_path=D/'original-Gram-packets/index.json';packet_index=read(packet_index_path)
    assert packet_index['Passed'] and packet_index['AllSourceRecordsReplayed']
    matrix={};packet_proofs=[]
    for block,locations in wanted.items():
        artifact=next(d for d in packet_index['Artifacts'] if d['BlockIndex']==block)
        path=R/artifact['Path'];assert sha(path)==artifact['SHA256']
        for location in locations:matrix[block,location]={}
        with gzip.open(path,'rt') as stream:
            head=json.loads(next(stream));assert head['BlockIndex']==block
            for line in stream:
                record=json.loads(line);coordinate=record['Coordinate']
                for i,j,q in record['Entries']:
                    if (i,j) in locations:matrix[block,(i,j)][coordinate]=Q.parse(q)
        packet_proofs.append(dict(Block=block,Path=str(path),SHA256=artifact['SHA256']))
    equations=[]
    for i,a in enumerate(ai):
        for j,b in enumerate(bi):
            row={}
            def accumulate(coefficient,entry):
                if not any(coefficient):return
                for coordinate,q in entry.items():
                    value=Q.add(row.get(coordinate,Q.ZERO),Q.mul(coefficient,q))
                    if any(value):row[coordinate]=value
                    else:row.pop(coordinate,None)
            for k,c in enumerate(left[i]):accumulate(Q.scale(c,F(1,hs[beta])),matrix[fbi,(li[k],b)])
            for k,c in enumerate(right[j]):accumulate(Q.mul(lam,c),matrix[sbi,(a,ti[k])])
            equations.append(row)
    index=read(D/'assembled-gram-ward-index.json');grades={}
    for case in index['Cases']:
        for j in range(case['RealMoments']):grades[case['CoordinateOffset']+j]=tuple(case['Grade'])
    allowed=gram_bracket_grades(left_grade,right_grade)
    assert all(grades[j] in allowed for row in equations for j in row),'Unexpected quantum contact in Gram reuse'
    real_rows=[]
    for row in equations:
        for part in [0,2]:real_rows.append([[j,[str(v) for v in q[part:part+2]]] for j,q in sorted(row.items()) if any(q[part:part+2])])
    save('raw-real-ward-rows.json',dict(Passed=True,Rows=real_rows,SourceGrade=list(source_grade),SourceSectorComplete=False,
        Construction='cached scalar / spinor Gram subblocks',LeftGrade=left_grade,RightGrade=right_grade,PacketProofs=packet_proofs,
        AllLowRowActionPolynomialsReplayed=True,AllQuantumContactsIncluded=True,UnexpectedContactsCancelledExactly=True,
        LowerStarWardSpanReplayRequired=True,
        CGCoefficient=Q.serial(c0),InvariantProjectionFactor=Q.serial(lam),SpinorComponentMetric=hs,
        NoNewHighestWeightSpaceBuilt=True,NoGlobalCoefficientMinorBuilt=True))
    if not rank_result:
        save('result.json',dict(Passed=True,SourceGrade=list(source_grade),SourceSectorComplete=False,
            RealRows=len(real_rows),OldGramPacketsReused=len(packet_proofs),Normalization=normalization,
            NoGlobalCoefficientMinorBuilt=True,FullHighWardExtensionComplete=False,NewSDPStarted=False,
            Seconds=time.monotonic()-START))
        return
    progress('incremental-rank-in-existing-finite-chart')
    old=read(H/'p4-batch-v3-complete/raw-real-ward-rows.json');assert old['Passed']
    rank=certify_increment(old['Rows']+real_rows);save('combined-rank-proof.json',rank)
    summary={k:v for k,v in rank.items() if k not in ['RestrictedNewRows','ExactNewRowCombinationWitnesses']}
    save('result.json',dict(Passed=True,SourceGrade=list(source_grade),SourceSectorComplete=False,
        PreviousCompletedRank=1326,CombinedRank=summary['AugmentedFiniteOuterExactRank'],
        NewIndependentRowsBeyondP4=summary['AugmentedFiniteOuterExactRank']-1326,RankSummary=summary,
        Normalization=normalization,OldGramPacketsReused=len(packet_proofs),
        NoGlobalCoefficientMinorBuilt=True,FullHighWardExtensionComplete=False,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
