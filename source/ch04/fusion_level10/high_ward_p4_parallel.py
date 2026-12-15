"""Checkpointed exact P^4 psi Ward regression, parallel over spin components.

Every component retains the full one- and three-contact bracket. The final
sum must independently pass the exact scalar test before becoming a candidate.
It is not a projected equality or a physical-domain/SDP certificate.
"""
import gzip,hashlib,json,multiprocessing,os,shutil,sys,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT'])
S=Path(os.environ['WARD_OUTPUT_ROOT'])
START=time.monotonic()
STATE=None

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def save(path,data):
    temporary=path.with_name(path.name+'.'+str(os.getpid())+'.tmp')
    temporary.write_text(json.dumps(data,indent=2));temporary.replace(path)

def emit(**data):print(json.dumps(data,separators=(',',':')),flush=True)

def initialize():
    global STATE
    if STATE is not None:return STATE
    from high_ward_frozen_sources import load_frozen_q_sources
    hashes=json.loads((HERE/'frozen-source-hashes.json').read_text())
    kernel=load_frozen_q_sources(str(R),json.dumps(hashes,sort_keys=True))
    from source.ch04.full_color_rotation import ward as W
    K=kernel.legacy;Q=K.S.Q
    for kind in 'xpf':
        assert W.B.action()[kind]['bar']==K.H.B.action()[kind]['bar']
        assert [tuple(c/3 for c in z) for z in W.B.action()[kind]['pair']]==K.H.B.action()[kind]['pair']
    vertices={}
    for name in ['fusion-plan.json','ward-fusion-plan.json','all-derivative-plan.json','full-ward-exception-fusion-plan.json']:
        p=R/name
        if p.is_file():
            for v in json.loads(p.read_text()).get('Vertices',[]):
                vertices[v['Group'],tuple(v['A']),tuple(v['B']),tuple(v['C'])]=v['ID']
    cfg=json.loads((HERE/'p4-canary-task.json').read_text())
    STATE=kernel,W,Q,vertices,cfg
    return STATE

def coupling(group,a,b,c,index):
    kernel,W,Q,vertices,cfg=initialize();zero=(0,)*len(a)
    if tuple(a)==zero:
        assert tuple(b)==tuple(c);return [(0,index,Q.ONE)]
    if tuple(b)==zero:
        assert tuple(a)==tuple(c);return [(index,0,Q.ONE)]
    return kernel.symbols.vertex_component(vertices[group,tuple(a),tuple(b),tuple(c)],1,index)

def source_component(beta):
    kernel,W,Q,vertices,cfg=initialize();sym=kernel.symbols
    task=cfg['Channel'];row=cfg['LeftRow'];out={}
    cc=coupling('color',task['LeftColor'],task['RightColor'],[0,0],0)
    ss=coupling('spin',task['LeftSpin'],[0,0,0,1],[0,0,0,1],beta)
    for ac,bc,c in cc:
        for ass,bs,s in ss:
            factor=Q.mul(c,s)
            l=sym.component(task['LeftSector'],row,ac,ass)
            r=sym.component(task['RightSector'],0,bc,bs)
            for (xs,ps,fs),z in l.items():
                assert len(xs)==4 and not ps and not fs
                for (rx,rp,rf),q in r.items():
                    assert not rx and not rp and len(rf)==1
                    kernel.legacy.S.addto(out,((),xs,rf),Q.mul(factor,Q.mul(z,q)))
    assert all(W.weight(m)==19 for m in out)
    return out

def read_poly(path):
    kernel,W,Q,vertices,cfg=initialize()
    with gzip.open(path,'rt') as f:raw=json.load(f)
    return {tuple(tuple(s) for s in mon):Q.parse(q) for mon,q in raw}

def part_task(task):
    index,alpha,beta,coefficient,fingerprint=task
    kernel,W,Q,vertices,cfg=initialize()
    path=S/('part-%02d.json.gz'%index);receipt=S/('part-%02d-receipt.json'%index)
    if receipt.is_file():
        d=json.loads(receipt.read_text())
        assert d['InputFingerprint']==fingerprint and sha(path)==d['OutputSHA256']
        return d
    start=time.monotonic()
    progress=S/('part-%02d-progress.json'%index)
    save(progress,dict(Stage='source',PID=os.getpid(),Alpha=alpha,Beta=beta))
    source=source_component(beta)
    save(progress,dict(Stage='exact-bracket',PID=os.getpid(),SourceTerms=len(source)))
    poly=W.contracted_ward([(Q.parse(coefficient),kernel.generator('Q',0,alpha),source)],
                           operation='graded_commutator',cutoff=20)
    # A single component need not be scalar. Invariance is checked only after
    # summing the complete scalar coupling, with no monomial truncation.
    temporary=path.with_name(path.name+'.'+str(os.getpid())+'.tmp')
    with gzip.open(temporary,'wt') as f:
        json.dump([[list(map(list,m)),list(map(str,q))] for m,q in sorted(poly.items())],f,separators=(',',':'))
    temporary.replace(path)
    result=dict(Passed=True,Part=index,Alpha=alpha,Beta=beta,InputFingerprint=fingerprint,
                SourceTerms=len(source),Terms=len(poly),OutputSHA256=sha(path),
                OutputWeights=sorted({W.weight(m) for m in poly}),Seconds=time.monotonic()-start)
    save(receipt,result);save(progress,dict(Stage='complete',**result))
    kernel.symbols.polys.clear()
    return result

def construct():
    assert S.is_absolute() and not S.is_symlink()
    # Launchers must supply an isolated output directory, never a frozen source.
    assert S.parent.name=='SU3-high-ward-continuation-20261209'
    S.mkdir(parents=True,exist_ok=True)
    assert S.resolve()==S and shutil.disk_usage(S).free>=8*1024**3
    mem=dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())
    available=int(mem['MemAvailable'].split()[0])*1024
    workers=min(8,int(os.environ.get('SLURM_CPUS_PER_TASK','1')),max(0,(available//1024**3-24)//12))
    assert workers>=1,'At least 36 GiB of actual available RAM is required'
    kernel,W,Q,vertices,cfg=initialize()
    inputs={'Code':sha(HERE/Path(__file__).name),'Loader':sha(HERE/'high_ward_frozen_sources.py'),
            'Task':sha(HERE/'p4-canary-task.json'),'FrozenHashes':sha(HERE/'frozen-source-hashes.json'),
            'RowGaugeIndex':sha(R/'rational-gauge-v2-index.json'),
            'PhysicalQCoordinates':sha(R/'physical-ward-coordinate-Q.json')}
    fingerprint=hashlib.sha256(json.dumps(inputs,sort_keys=True).encode()).hexdigest()
    contract=dict(InputHashes=inputs,InputFingerprint=fingerprint,DataRoot=str(R),OutputRoot=str(S),
                  Workers=workers,ActualAvailableRAMBytes=available,AllContractionChannels=True,
                  IncludedInPhysicalSDP=False)
    manifest=S/'manifest.json'
    if manifest.is_file():assert json.loads(manifest.read_text())['InputFingerprint']==fingerprint
    else:save(manifest,contract)
    terms=coupling('spin',[0,0,0,1],[0,0,0,1],[0,0,0,0],0)
    tasks=[(i,a,b,list(map(str,c)),fingerprint) for i,(a,b,c) in enumerate(terms)]
    emit(Type='progress',Stage='parallel-P4-starting',Directory=str(S),Workers=workers,
         Parts=len(tasks),JobID=os.environ.get('SLURM_JOB_ID'),Host=os.uname().nodename)
    completed=[]
    with multiprocessing.get_context('fork').Pool(workers) as pool:
        for d in pool.imap_unordered(part_task,tasks,chunksize=1):
            completed.append(d)
            save(S/'progress.json',dict(Stage='component-brackets',Completed=len(completed),
                 Total=len(tasks),Seconds=time.monotonic()-START,Receipts=completed))
            emit(Type='progress',Stage='component-complete',Part=d['Part'],Completed=len(completed),Total=len(tasks))
    poly={}
    for task in tasks:
        for m,q in read_poly(S/('part-%02d.json.gz'%task[0])).items():kernel.legacy.S.addto(poly,m,q)
    save(S/'progress.json',dict(Stage='checking-scalar-invariance',Terms=len(poly),Seconds=time.monotonic()-START))
    record=W.candidate_record(poly,source_hashes=inputs,cutoff=20)
    record.update(ID='P4psi-QBracket-parallel-canary',Family='QBracket',MultiplierGrade=[0,4,1],
                  SourceGrowth='2',FiniteNormSourceUnderAdoptedTailModel=True)
    path=S/'candidate.json.gz';temporary=path.with_name(path.name+'.tmp')
    with gzip.open(temporary,'wt') as f:json.dump(record,f,separators=(',',':'))
    temporary.replace(path)
    result=dict(Passed=True,Terms=len(poly),OutputWeights=record['OutputWeights'],
                ExactScalarInvariant=True,Components=len(tasks),InputFingerprint=fingerprint,
                CandidateSHA256=sha(path),Seconds=time.monotonic()-START,
                MomentProjectionPending=True,NewEqualityRankComputed=False,IncludedInPhysicalSDP=False)
    save(S/'result.json',result);emit(Type='complete',Directory=str(S),Result=result)

if __name__=='__main__':
    try:construct()
    except Exception:
        if S.is_dir():save(S/'error.json',dict(Error=traceback.format_exc()))
        raise
