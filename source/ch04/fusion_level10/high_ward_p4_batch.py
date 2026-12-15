"""Project all fourteen P^4 psi sources by exact reverse coefficient access.

The character-complete source sector uses the full X^4 covariant basis
with X renamed P. This is one source grade of the full high-Ward extension.
It does not add Gram rows and never sets an auxiliary moment to zero.
"""
import hashlib,json,multiprocessing,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
ORACLE=None;SOURCES=None;GENERATORS=None;Q=None;W=None;KEYS=None
START=time.monotonic()


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads(path.read_text())
def save(name,data):(S/name).write_text(json.dumps(data,separators=(',',':')))
def progress(stage,**kwargs):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**kwargs))


def evaluate(mon):
    from high_ward_reverse_functional import reverse_functional
    result={}
    for alpha,generator in enumerate(GENERATORS):
        functional=reverse_functional(generator,mon,(0,4,1),W)
        for source_mon,q in functional.items():
            for index,source in enumerate(SOURCES):
                for (left,right),value in source.coefficients(alpha,source_mon):
                    key=(index,left,right)
                    z=Q.add(result.get(key,Q.ZERO),Q.mul(q,value))
                    if any(z):result[key]=z
                    else:result.pop(key,None)
    return [Q.serial(result.get(key,Q.ZERO)) for key in KEYS]


def solve_many(matrix,columns):
    """One faithful rational solve, with every RHS and Q4 equation replayed."""
    sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
    from flint import fmpq,fmpq_mat
    n=len(matrix);count=len(columns);left=fmpq_mat(4*n,4*n);right=fmpq_mat(4*n,count)
    for i,row in enumerate(matrix):
        for k,rhs in enumerate(columns):
            for c,q in enumerate(rhs[i]):right[4*i+c,k]=fmpq(str(q))
        for j,q in enumerate(row):
            for u,a in enumerate(q):
                if not a:continue
                for v in range(4):
                    ip=u//2+v//2;rp=u%2+v%2;c=2*(ip%2)+rp%2
                    left[4*i+c,4*j+v]+=fmpq(str(a))*((-1)**(ip//2)*2**(rp//2))
    solution=left.solve(right);assert left*solution==right
    out=[[Q.parse([str(solution[4*i+c,k]) for c in range(4)]) for i in range(n)] for k in range(count)]
    for coefficients,rhs in zip(out,columns):
        for row,expected in zip(matrix,rhs):
            value=Q.ZERO
            for a,b in zip(row,coefficients):value=Q.add(value,Q.mul(a,b))
            assert value==expected,'Exact Q4 projection replay'
    return out,dict(FaithfulRationalOrder=4*n,RightHandSides=count,AllRationalAndQ4EquationsReplayed=True)


def prepare():
    global ORACLE,SOURCES,GENERATORS,Q,W,KEYS
    from high_ward_frozen_sources import load_frozen_q_sources
    from high_ward_coefficient_oracle import CoefficientOracle
    from high_ward_source_oracle import SourceOracle
    from high_ward_multiplier_plan import channels
    from high_ward_project_p4 import current_coefficients,certify_increment
    canary=read(H/'source-canary-v2-complete/result.json');assert canary['Passed']
    canary_sub=read(H/'source-canary-v2-submission.json')
    for name in ['high_ward_coefficient_oracle.py','high_ward_source_oracle.py','high_ward_reverse_functional.py']:
        assert sha(HERE/name)==sha(Path(canary_sub['Source'])/name),'Coefficient engine differs from independent regression'
    hashes=read(HERE/'frozen-source-hashes.json')
    kernel=load_frozen_q_sources(str(R),json.dumps(hashes,sort_keys=True));Q=kernel.legacy.S.Q
    from source.ch04.full_color_rotation import ward as ward
    W=ward;ORACLE=CoefficientOracle(kernel,W)
    path=R/'projection-manifest.json';manifest=read(path)
    left=[t for t in manifest['Sectors'] if t['Grade']==[4,0,0]]
    right=[t for t in manifest['Sectors'] if t['Grade']==[0,0,1]]
    channel_list=channels(left,right)
    for channel in channel_list:channel['LeftSpeciesRelabel']={'X':'P'}
    SOURCES=[SourceOracle(ORACLE,c) for c in channel_list]
    KEYS=[(index,l,r) for index,c in enumerate(channel_list) for l in range(c['LeftRows']) for r in range(c['RightRows'])]
    assert len(KEYS)==14 and all(source.grade==(0,4,1) for source in SOURCES)
    GENERATORS=[kernel.generator('Q',0,i) for i in range(16)]
    minors={};probes={};operations={}
    for tag in ['240','132','020']:
        sub=read(H/('minor-'+tag+'-v1-submission.json'));root=Path(sub['OutputRoot']);receipt=read(root/'result.json')
        assert receipt['Passed'] and sha(root/'minor.json')==receipt['MinorSHA256']
        minor=read(root/'minor.json');grade=tuple(minor['Grade']);minors[grade]=(minor,receipt)
        probes[grade]=[tuple(tuple(s) for s in row['Monomial']) for row in minor['CoefficientRows']]
        h=read(R/'hermitian-entry-maps'/('-'.join(map(str,grade))+'.json'));raw=read(R/h['SourceMap'])
        blocks={b['ID']:b for b in read(R/'gram-contraction-plan.json')['Blocks']};ops=[]
        for entry in minor['SelectedOriginalEntries']:
            e=raw['Entries'][entry];block=blocks[e['Block']]
            def find(p):return next(row for row in block['Rows'] if row['SectorID']==e[p+'SectorID'] and row['SectorRow']==e[p+'SectorRow'])
            ops.append((block,find('Left'),find('Right')))
        operations[grade]=ops
    # Require the separately audited reference projection before extending
    # its complete source grade. Fresh holdouts below do not enter the solve.
    reference=read(H/'project-p4-v4-complete/raw-real-ward-rows.json')
    assert reference['Passed']
    import random
    from high_ward_minor_prepare import sample_support
    import high_ward_minor_prepare as preparer
    preparer.ORACLE=ORACLE
    extras={}
    for grade,ops in operations.items():
        preparer.OPS=ops;rng=random.Random(230041+sum((i+1)*v for i,v in enumerate(grade)));extra=[]
        for attempt in range(1000):
            mon=sample_support(attempt%len(ops),rng)
            if mon is not None and mon not in probes[grade] and mon not in extra:extra.append(mon)
            if len(extra)>=8:break
        extras[grade]=extra
    targets=list(dict.fromkeys(mon for grade in sorted(probes) for mon in probes[grade]+extras[grade]))
    return locals()


def main():
    state=prepare();targets=state['targets']
    workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
    progress('factorized-P4-source-coefficients',Completed=0,Total=len(targets),Sources=len(KEYS),Workers=workers)
    values={}
    with multiprocessing.get_context('fork').Pool(workers) as pool:
        for mon,result in zip(targets,pool.imap(evaluate,targets,chunksize=1)):
            values[mon]=[Q.parse(q) for q in result]
            progress('factorized-P4-source-coefficients',Completed=len(values),Total=len(targets),Sources=len(KEYS),Workers=workers)
    save('coefficient-functionals.json',dict(Passed=True,SourceKeys=KEYS,
         Values=[[list(map(list,m)),[Q.serial(q) for q in values[m]]] for m in targets]))
    finish_projection(state,values)


def finish_projection(state,values):
    minors=state['minors'];probes=state['probes'];extras=state['extras']
    channel_list=state['channel_list'];path=state['path'];operations=state['operations']
    coordinates=[{} for _ in KEYS];projection_proofs=[]
    for grade,(minor,receipt) in sorted(minors.items()):
        progress('exact-P4-batch-projection',Grade=grade,Dimension=minor['Dimension'],Sources=len(KEYS))
        matrix=[[Q.parse(q) for q in row['Coefficients']] for row in minor['CoefficientRows']]
        rhs=[[values[m][index] for m in probes[grade]] for index in range(len(KEYS))]
        solutions,proof=solve_many(matrix,rhs)
        offset,chart,chartproof=current_coefficients(list(grade),minor,Q)
        for index,coefficients in enumerate(solutions):
            for j in range(minor['Dimension']):
                value=Q.ZERO
                for a,row in zip(coefficients,chart):value=Q.add(value,Q.mul(a,row[j]))
                if any(value):coordinates[index][offset+j]=value
        for mon in extras[grade]:
            basis=[ORACLE.leading_entry(*op,mon) for op in operations[grade]]
            for index,coefficients in enumerate(solutions):
                value=Q.ZERO
                for a,b in zip(coefficients,basis):value=Q.add(value,Q.mul(a,b))
                assert value==values[mon][index],'Independent complete-sector coefficient replay'
        projection_proofs.append(dict(Grade=grade,Dimension=minor['Dimension'],MinorSHA256=receipt['MinorSHA256'],
             ExactSolve=proof,AdditionalExactProbes=len(extras[grade])*len(KEYS),CurrentChart=chartproof))
    rows=[]
    for source in coordinates:
        for part in [0,2]:rows.append([[j,[str(v) for v in q[part:part+2]]] for j,q in sorted(source.items()) if any(q[part:part+2])])
    save('raw-real-ward-rows.json',dict(Passed=True,Rows=rows,SourceKeys=KEYS,Channels=channel_list,ProjectionProofs=projection_proofs,
         SourceSectorCharacterDimension=14,CompleteSourceSector=True,SourceGrade=[0,4,1],
         ScalarInvariantByExactIntertwinerConstruction=True,NoAuxiliaryMomentSetToZero=True,
         ProjectionManifestSHA256=sha(path),IndependentCoefficientCanaryPassed=True))
    progress('exact-P4-sector-rank',RealRows=sum(bool(row) for row in rows))
    rank=certify_increment(rows);save('rank-result.json',rank)
    summary={k:v for k,v in rank.items() if k not in ['RestrictedNewRows','ExactNewRowCombinationWitnesses']}
    assert summary['AdditionalIndependentEqualities']>=1,'Complete source sector lost the independently audited candidate'
    save('result.json',dict(Passed=True,SourceGrade=[0,4,1],Sources=14,CompleteSourceSector=True,
         ProjectionProofs=projection_proofs,FiniteEqualityRankResult=summary,RankProofSHA256=sha(S/'rank-result.json'),
         SourceFiniteNormUnderAdoptedTailModel=True,PhysicalDomainCertifiedUnconditionally=False,
         FullHighWardExtensionComplete=False,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
