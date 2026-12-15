"""Distributed exact summation and Lie-invariance audit of 16 Ward parts.

Each rank reads one immutable part, partitions by the monomial, and sums
one output partition. Raising-operator contributions are partitioned again
and checked exactly, across all monomials. Only then is a candidate emitted.
"""
import gzip,hashlib,importlib.util,json,os,pickle,sys,time,traceback
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent
OWN=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
B='/rmprog/slurm/v22.05.7/bin/';N=16
RANK=int(os.environ.get('SLURM_PROCID','0'))
START=time.monotonic();ZERO=(Fraction(0),)*4

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
    return h.hexdigest()
def save(name,data):
    path=OWN/name;t=path.with_name(path.name+'.%d.tmp'%os.getpid())
    t.write_text(json.dumps(data,indent=2));t.replace(path)
def wait(path):
    deadline=time.monotonic()+20*3600
    while not path.exists():
        errors=list(OWN.glob('rank-*.error.json'))
        if errors:raise RuntimeError(errors[0].read_text()[-2500:])
        assert time.monotonic()<deadline,('Stage dependency timeout',str(path))
        time.sleep(1)
    return json.loads(path.read_text())
def addto(out,mon,q):
    old=out.get(mon)
    if old is None:
        if any(q):out[mon]=q
        return
    value=tuple(a if not b else b if not a else a+b for a,b in zip(old,q))
    if any(value):out[mon]=value
    else:out.pop(mon,None)
def bucket(mon):return hash(mon)%N
def dump(name,poly):
    p=OWN/name;t=p.with_name(p.name+'.%d.tmp'%os.getpid())
    with gzip.open(t,'wb',compresslevel=1) as f:pickle.dump(poly,f,protocol=4)
    t.replace(p);return {'Path':str(p),'SHA256':sha(p),'Terms':len(poly)}
class RestrictedUnpickler(pickle.Unpickler):
    def find_class(self,module,name):
        if (module,name)==('fractions','Fraction'):return Fraction
        raise pickle.UnpicklingError('Unexpected class in own coefficient checkpoint')
def load(rec):
    p=Path(rec['Path']);assert p.parent==OWN and sha(p)==rec['SHA256']
    with gzip.open(p,'rb') as f:data=RestrictedUnpickler(f).load()
    assert isinstance(data,dict) and len(data)==rec['Terms']
    return data
def queue(jid):
    import subprocess
    rows=subprocess.check_output([B+'squeue','-h','-u','yangzhenb','-o','%i|%j|%T'],universal_newlines=True,timeout=12).splitlines()
    matches=[row.split('|',1)[1] for row in rows if row.split('|',1)[0]==jid]
    assert len(matches)<=1
    return matches[0] if matches else ''

def main():
    assert int(os.environ.get('SLURM_NTASKS','1'))==N and 0<=RANK<N
    OWN.mkdir(parents=True,exist_ok=True)
    available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))
    assert available>=64*1024**2,'Actual RAM below the admitted 64 GiB per rank'
    sub=json.loads((H/'p4-parallel-submission-v2.json').read_text());source=Path(sub['Source']);target=Path(sub['OutputRoot'])
    manifest=json.loads((target/'manifest.json').read_text());fingerprint=manifest['InputFingerprint']
    assert sha(source/'high_ward_p4_parallel.py')==manifest['InputHashes']['Code']
    os.environ['WARD_OUTPUT_ROOT']=str(target);sys.path.insert(0,str(source))
    spec=importlib.util.spec_from_file_location('high_ward_p4_parallel',source/'high_ward_p4_parallel.py')
    M=importlib.util.module_from_spec(spec);sys.modules[spec.name]=M;spec.loader.exec_module(M)
    kernel,W,Q,vertices,cfg=M.initialize()
    anchors=[bucket(((),(),())),bucket(((0,1),(3,4),(1,8))),bucket(((71,),(),(0,16,93,127)))]
    record=wait(target/('part-%02d-receipt.json'%RANK));part=target/('part-%02d.json.gz'%RANK)
    assert record['Passed'] and record['InputFingerprint']==fingerprint and sha(part)==record['OutputSHA256']
    save('validated-%02d.json'%RANK,dict(Passed=True,InputSHA256=record['OutputSHA256'],
        InputFingerprint=fingerprint,HashAnchors=anchors,JobID=os.environ.get('SLURM_JOB_ID')))
    if RANK==0:
        checked=[wait(OWN/('validated-%02d.json'%i)) for i in range(N)]
        assert all(r['HashAnchors']==anchors and r['InputFingerprint']==fingerprint for r in checked)
        ready=target/'result.json';existing=json.loads(ready.read_text()) if ready.exists() else None
        if existing and existing['Passed']:
            assert sha(target/'candidate.json.gz')==existing['CandidateSHA256']
            save('safe-to-finalize.json',dict(ReuseExistingCandidate=True));return
        import subprocess
        q=queue('17331309')
        if q:
            assert q.startswith('su3-high-Ward-p4-helpers-v1|')
            p=subprocess.run([B+'scancel','17331309'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,timeout=12)
            assert p.returncode==0,p.stderr
            deadline=time.monotonic()+120
            while queue('17331309'):
                assert time.monotonic()<deadline;time.sleep(2)
        save('safe-to-finalize.json',dict(ReuseExistingCandidate=False,OriginalParts=N,
            AllInputPayloadSHA256Verified=True,HelperAllocationStoppedOnlyAfterAllCheckpointsVerified=True,
            UnrelatedJobsChanged=False,InputReceipts=checked))
    ready=wait(OWN/'safe-to-finalize.json')
    if ready['ReuseExistingCandidate']:return
    split_receipt=OWN/('split-%02d.json'%RANK)
    if not split_receipt.exists():
        save('rank-%02d.progress.json'%RANK,dict(Stage='partitioning-exact-part'))
        with gzip.open(part,'rt') as f:raw=json.load(f)
        assert len(raw)==record['Terms']
        pieces=[{} for _ in range(N)]
        for mon,q in raw:
            mon=tuple(tuple(s) for s in mon);pieces[bucket(mon)][mon]=Q.parse(q)
        del raw
        files=[]
        for j,poly in enumerate(pieces):files.append(dump('input-%02d-to-%02d.pkl.gz'%(RANK,j),poly));pieces[j]=None
        save(split_receipt.name,dict(Passed=True,Files=files,InputSHA256=record['OutputSHA256']))
    splits=[wait(OWN/('split-%02d.json'%i)) for i in range(N)]
    final_receipt=OWN/('summed-%02d.json'%RANK)
    if final_receipt.exists():poly=load(wait(final_receipt)['File'])
    else:
        save('rank-%02d.progress.json'%RANK,dict(Stage='summing-exact-monomial-partition'))
        poly={}
        for split in splits:
            packet=load(split['Files'][RANK])
            for mon,q in packet.items():addto(poly,mon,q)
            del packet
        assert all(bucket(mon)==RANK and not any(W.B.weight_of(mon)) for mon in poly),'Exact Cartan invariance'
        rec=dump('summed-%02d.pkl.gz'%RANK,poly)
        save(final_receipt.name,dict(Passed=True,File=rec,CartanWeightChecks=len(poly),
            Grades=sorted({tuple(map(len,m)) for m in poly}),Weights=sorted({W.weight(m) for m in poly})))
    # Each rank computes raising contributions from its disjoint input bucket.
    raised_receipt=OWN/('raised-%02d.json'%RANK)
    if not raised_receipt.exists():
        files=[]
        for root,edge in enumerate(W.B.action()['raise']):
            save('rank-%02d.progress.json'%RANK,dict(Stage='raising-operator-map',Root=root))
            derived=W.P.derive(poly,edge);pieces=[{} for _ in range(N)]
            for mon,q in derived.items():pieces[bucket(mon)][mon]=q
            del derived
            rows=[]
            for j,data in enumerate(pieces):rows.append(dump('raise-%d-%02d-to-%02d.pkl.gz'%(root,RANK,j),data));pieces[j]=None
            files.append(rows)
        save(raised_receipt.name,dict(Passed=True,Files=files))
    del poly
    maps=[wait(OWN/('raised-%02d.json'%i)) for i in range(N)]
    for root in range(6):
        save('rank-%02d.progress.json'%RANK,dict(Stage='raising-operator-exact-reduction',Root=root))
        residual={}
        for data in maps:
            terms=load(data['Files'][root][RANK])
            for mon,q in terms.items():addto(residual,mon,q)
            del terms
        assert not residual,('Nonzero exact raising residual',root,RANK,len(residual))
    save('invariant-%02d.json'%RANK,dict(Passed=True,RaisingOperators=6,NonzeroResidualTerms=0,
        AllSourceBucketsIncluded=N,AllMonomialsChecked=True))
    if RANK!=0:return
    invariants=[wait(OWN/('invariant-%02d.json'%i)) for i in range(N)]
    summed=[wait(OWN/('summed-%02d.json'%i)) for i in range(N)]
    terms=sum(r['File']['Terms'] for r in summed)
    output=target/'candidate.json.gz';temp=output.with_name(output.name+'.distributed.tmp')
    header=dict(Schema='SU3-output-cutoff-Ward-candidate-v1',OutputWeights=sorted({w for r in summed for w in r['Weights']}),
        SourceHashes=manifest['InputHashes'],ExactScalarInvariant=True,DomainAdmissionPending=True,
        MomentProjectionPending=True,IncludedInPhysicalSDP=False,ID='P4psi-QBracket-parallel-canary',
        Family='QBracket',MultiplierGrade=[0,4,1],SourceGrowth='2',FiniteNormSourceUnderAdoptedTailModel=True)
    with gzip.open(temp,'wt',compresslevel=1) as f:
        f.write('{"Polynomial":[');first=True
        for r in summed:
            data=load(r['File']);packet=[]
            for mon,q in data.items():
                packet.append([list(map(list,mon)),list(map(str,q))])
                if len(packet)>=10000:
                    if not first:f.write(',')
                    f.write(json.dumps(packet,separators=(',',':'))[1:-1]);first=False;packet=[]
            if packet:
                if not first:f.write(',')
                f.write(json.dumps(packet,separators=(',',':'))[1:-1]);first=False
            del data
        f.write('],'+json.dumps(header,separators=(',',':'))[1:])
    temp.replace(output)
    proof=dict(Passed=True,ExactScalarInvariant=True,InputFingerprint=fingerprint,
        Partitions=N,InputReceipts=ready['InputReceipts'],SummationReceipts=summed,
        LieInvarianceReceipts=invariants,AllSixSimpleRaisingOperatorsExactlyZero=True,
        NoMomentOmitted=True,NoFloatingPointArithmetic=True,CandidateSHA256=sha(output),Terms=terms,
        CodeSHA256=sha(HERE/Path(__file__).name),Seconds=time.monotonic()-START)
    save('result.json',proof)
    result=dict(Passed=True,Terms=terms,OutputWeights=header['OutputWeights'],ExactScalarInvariant=True,
        Components=N,InputFingerprint=fingerprint,CandidateSHA256=proof['CandidateSHA256'],
        Seconds=time.monotonic()-START,MomentProjectionPending=True,NewEqualityRankComputed=False,
        IncludedInPhysicalSDP=False,DistributedInvarianceProof=str(OWN/'result.json'),
        DistributedInvarianceProofSHA256=sha(OWN/'result.json'))
    p=target/'result.json';t=p.with_name(p.name+'.distributed.tmp');t.write_text(json.dumps(result,indent=2));t.replace(p)
    print(json.dumps(dict(Passed=True,Terms=terms,SourceDirectory=str(target))),flush=True)

if __name__=='__main__':
    try:main()
    except Exception:
        if OWN.is_dir():save('rank-%02d.error.json'%RANK,dict(Error=traceback.format_exc()))
        raise
