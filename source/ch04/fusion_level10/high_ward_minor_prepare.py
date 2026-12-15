"""Prepare exact coefficient minors for the existing Hermitian moment chart.

A nonzero finite-field minor certifies independence over Q(i,sqrt(2)); it
is only used for choosing coefficients. Subsequent Ward coordinates must
be solved and replayed over the exact characteristic-zero field.
"""
import hashlib,importlib.util,itertools,json,multiprocessing,os,random,sys,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
ORACLE=None;OPS=None
START=time.monotonic()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,d):
    p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,indent=2));t.replace(p)
def evaluate(packet):
    mon,columns=packet
    return [(j,[str(x) for x in ORACLE.leading_entry(*OPS[j],mon)]) for j in columns]

def sample_support(index,rng):
    block,left,right=OPS[index];sym=ORACLE.sym;Q=ORACLE.Q;W=ORACLE.W
    sid=right['SectorID'] if left['SectorID']=='vacuum' else left['SectorID']
    metric=sym.sector(sid)['OutputComponentMetricFactors']
    # A few component choices suffice to sample support. The coefficient
    # evaluator always performs the complete trace, with all components.
    ci=rng.choice([0,len(metric['Color'])-1]);si=rng.choice([0,len(metric['Spin'])-1])
    def poly(row):
        return { ((),(),()):Q.ONE } if row['SectorID']=='vacuum' else sym.component(row['SectorID'],row['SectorRow'],ci,si)
    lp=tuple(W.dagger(poly(left)));rp=tuple(poly(right))
    if not lp or not rp:return None
    for _ in range(20):
        a=rng.choice(lp);b=rng.choice(rp)
        if set(a[2])&set(b[2]):continue
        return tuple(tuple(sorted(x+y)) for x,y in zip(a,b))
    return None

def main():
    global ORACLE,OPS
    S.mkdir(parents=True,exist_ok=True)
    from high_ward_frozen_sources import load_frozen_q_sources
    from high_ward_coefficient_oracle import CoefficientOracle
    kernel=load_frozen_q_sources(str(R),json.dumps(json.loads((HERE/'frozen-source-hashes.json').read_text()),sort_keys=True))
    from source.ch04.full_color_rotation import ward as W
    ORACLE=CoefficientOracle(kernel,W);Q=ORACLE.Q
    grade=json.loads(os.environ['WARD_MINOR_GRADE']) if os.environ.get('WARD_MINOR_GRADE') else json.loads((HERE/'minor-task.json').read_text())['Grade']
    tag='-'.join(map(str,grade))
    hp=R/'hermitian-entry-maps'/(tag+'.json');hr=hp.with_name(tag+'.result.json')
    h=json.loads(hp.read_text());receipt=json.loads(hr.read_text())
    assert h['Passed'] and receipt['Passed'] and sha(hp)==receipt['OutputSHA256']
    rawpath=R/h['SourceMap'];assert sha(rawpath)==h['SourceMapSHA256']
    raw=json.loads(rawpath.read_text());m=h['Moments']
    assert raw['IndependentCharacterDimension']==m and h['ExactAdjointClosure']
    plan=json.loads((R/'gram-contraction-plan.json').read_text());blocks={b['ID']:b for b in plan['Blocks']}
    selected=h['ChosenEntryIndices'];assert len(selected)==m
    OPS=[]
    for entry in selected:
        e=raw['Entries'][entry];block=blocks[e['Block']]
        def find(prefix):
            return next(row for row in block['Rows'] if row['SectorID']==e[prefix+'SectorID'] and row['SectorRow']==e[prefix+'SectorRow'])
        left,right=find('Left'),find('Right');assert [a+b for a,b in zip(left['Grade'],right['Grade'])]==grade
        OPS.append((block,left,right))
    inputs={'Code':sha(HERE/Path(__file__).name),'Oracle':sha(HERE/'high_ward_coefficient_oracle.py'),
            'HermitianMap':sha(hp),'SourceMap':sha(rawpath),'GramPlan':sha(R/'gram-contraction-plan.json'),
            'RowGaugeIndex':sha(R/'rational-gauge-v2-index.json')}
    fingerprint=hashlib.sha256(json.dumps(inputs,sort_keys=True).encode()).hexdigest()
    prior=S/'minor.json'
    if prior.exists():
        d=json.loads(prior.read_text());assert d['Passed'] and d['InputFingerprint']==fingerprint
        return
    prime=1000033
    spec=importlib.util.spec_from_file_location('minor_finite_field',R/'finite_field.py');F=importlib.util.module_from_spec(spec);spec.loader.exec_module(F)
    root2=F.sqrt_mod(2,prime);imag=F.sqrt_mod(-1,prime)
    def embed(q):
        out=0
        for value,factor in zip(q,[1,root2,imag,root2*imag]):
            den=int(value.denominator)%prime;assert den
            out+=int(value.numerator)%prime*pow(den,prime-2,prime)*factor
        return out%prime
    available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))//1024**2
    workers=min(16,int(os.environ.get('SLURM_CPUS_PER_TASK','1')),max(0,(available-16)//8),m);assert workers>=1
    chunks=[list(range(i,m,workers)) for i in range(workers)]
    rng=random.Random(20261210+sum((i+1)*v for i,v in enumerate(grade)))
    basis={};rows=[];seen=set();attempt=0
    checkpoint=S/'minor-progress-rows.json'
    if checkpoint.exists():
        old=json.loads(checkpoint.read_text());assert old['InputFingerprint']==fingerprint
        for row in old['Rows']:
            pivot=row['Pivot'];basis[pivot]=row['ReducedModularVector'];rows.append(row)
            seen.add(tuple(tuple(s) for s in row['Monomial']))
    save('progress.json',dict(Stage='coefficient-minor',Grade=grade,Rank=len(rows),TargetRank=m,Workers=workers))
    with multiprocessing.get_context('fork').Pool(workers) as pool:
        while len(rows)<m:
            attempt+=1;assert attempt<=max(10000,300*m),'Coefficient-minor sampling exhausted'
            mon=sample_support((attempt-1)%m,rng)
            if mon is None or mon in seen:continue
            seen.add(mon)
            assert list(map(len,mon))==grade and not any(ORACLE.weight(mon))
            values=[Q.ZERO]*m
            for packet in pool.map(evaluate,[(mon,c) for c in chunks]):
                for j,q in packet:values[j]=Q.parse(q)
            vector=[embed(q) for q in values]
            for col,row in sorted(basis.items()):
                a=vector[col]
                if a:vector=[(x-a*y)%prime for x,y in zip(vector,row)]
            pivot=next((i for i,x in enumerate(vector) if x),None)
            if pivot is None:continue
            inverse=pow(vector[pivot],prime-2,prime);vector=[x*inverse%prime for x in vector]
            basis[pivot]=vector
            rows.append(dict(Monomial=list(map(list,mon)),Coefficients=[list(map(str,q)) for q in values],
                             Pivot=pivot,ReducedModularVector=vector,Attempt=attempt))
            save('minor-progress-rows.json',dict(InputFingerprint=fingerprint,Rows=rows))
            save('progress.json',dict(Stage='coefficient-minor',Grade=grade,Rank=len(rows),TargetRank=m,
                Workers=workers,Attempts=attempt,Seconds=time.monotonic()-START))
    sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
    from flint import nmod_mat
    matrix=nmod_mat([[embed(Q.parse(q)) for q in row['Coefficients']] for row in rows],prime)
    determinant=int(matrix.det());assert determinant
    # Exact Hermitian-coordinate coefficients of these basis invariants,
    # using the frozen original-entry adjoint recipe with its full scaling.
    coefficient_rows=[]
    for entry in selected:
        values=[]
        for recipe in h['Recipe']:
            col=raw['CoefficientRows'][recipe['OriginalColumn']]
            q=Q.add(Q.parse(col[entry]),Q.scale(Q.conj(Q.parse(col[h['ReverseEntryIndices'][entry]])),recipe['AdjointSign']))
            if recipe['Phase']:q=Q.mul(q,(Q.F(0),Q.F(0),Q.F(1),Q.F(0)))
            values.append(Q.serial(q))
        coefficient_rows.append(values)
    result=dict(Passed=True,Grade=grade,Dimension=m,CharacterDimension=m,
        InputHashes=inputs,InputFingerprint=fingerprint,SelectedOriginalEntries=selected,
        CoefficientRows=rows,SelectedEntryHermitianCoordinates=coefficient_rows,
        Prime=prime,Sqrt2Residue=root2,ImaginaryResidue=imag,NonzeroMinorDeterminant=determinant,
        NonzeroMinorProvesExactIndependence=True,CoordinateSolutionsStillRequireExactReplay=True,
        NoFloatingPointArithmetic=True,Seconds=time.monotonic()-START,IncludedInPhysicalSDP=False)
    save('minor.json',result);save('result.json',dict(Passed=True,Grade=grade,Dimension=m,
        MinorSHA256=sha(S/'minor.json'),Seconds=time.monotonic()-START))
    print(json.dumps(dict(Passed=True,Grade=grade,Dimension=m,Directory=str(S))),flush=True)
if __name__=='__main__':
    try:main()
    except Exception:
        if S.is_dir():save('error.json',dict(Error=traceback.format_exc()))
        raise
