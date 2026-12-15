"""Distribute independent P4 coefficient probes; keep the exact final solve."""
import ast,base64,hashlib,io,json,multiprocessing,os,time,zipfile
from pathlib import Path
import high_ward_p4_batch as B
H=B.H;S=B.S


def manifest_hash(state,engine_sha=None):
    data=dict(Targets=state['targets'],SourceKeys=B.KEYS,
              Minors={str(grade):rec['MinorSHA256'] for grade,(_,rec) in state['minors'].items()},
              EngineSHA256=engine_sha or B.sha(Path(B.__file__)))
    return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()


def evaluate_index(packet):
    index,mon=packet
    return dict(Index=index,Monomial=list(map(list,mon)),Values=B.evaluate(mon))


def shard(state):
    index=int(os.environ['WARD_P4_SHARD_INDEX']);count=int(os.environ['WARD_P4_SHARD_COUNT'])
    assert 0<=index<count<=32
    targets=state['targets'];packets=[(i,mon) for i,mon in enumerate(targets) if i%count==index]
    workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);done=[]
    B.progress('distributed-P4-coefficients',Shard=index,Shards=count,Completed=0,Total=len(packets),Workers=workers)
    with multiprocessing.get_context('fork').Pool(workers) as pool:
        for result in pool.imap_unordered(evaluate_index,packets,chunksize=1):
            B.save('probe-%03d.json'%result['Index'],result);done.append(result)
            B.progress('distributed-P4-coefficients',Shard=index,Shards=count,Completed=len(done),Total=len(packets),Workers=workers)
    B.save('coefficients.json',dict(Passed=True,Shard=index,Shards=count,TargetManifestSHA256=manifest_hash(state),Coefficients=done))
    B.save('result.json',dict(Passed=True,Shard=index,Shards=count,Completed=len(done),Workers=workers,
         TargetManifestSHA256=manifest_hash(state),CoefficientFileSHA256=B.sha(S/'coefficients.json'),
         FullHighWardExtensionComplete=False,NewSDPStarted=False))


def terminal(path):
    if not path.exists():return False
    with path.open('rb') as f:f.seek(max(0,path.stat().st_size-131072));tail=f.read().decode(errors='replace')
    for line in tail.splitlines():
        try:
            if json.loads(line).get('Type')=='complete':return True
        except ValueError:pass
    return False


def decode(path):
    chunks=[];end=None
    for line in path.read_text().splitlines():
        try:d=json.loads(line)
        except ValueError:continue
        if d.get('Type')=='archive-chunk':
            part=base64.b64decode(d['Data']);assert hashlib.sha256(part).hexdigest()==d['SHA256']
            assert d['Offset']==sum(map(len,chunks));chunks.append(part)
        elif d.get('Type')=='complete':end=d
    assert end and end['Passed'],'A coefficient shard failed; do not omit it'
    raw=b''.join(chunks);assert len(raw)==end['ArchiveBytes'] and hashlib.sha256(raw).hexdigest()==end['ArchiveSHA256']
    files={r['Path']:r for r in end['Files']}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert set(z.namelist())==set(files)
        for name in z.namelist():
            data=z.read(name);rec=files[name]
            assert len(data)==rec['Bytes'] and hashlib.sha256(data).hexdigest()==rec['SHA256']
        data=z.read('coefficients.json')
        assert hashlib.sha256(data).hexdigest()==end['Result']['CoefficientFileSHA256']
        return json.loads(data),end['ArchiveSHA256']


def aggregate(state):
    meta=B.read(H/'p4-distributed-v1.json');original=Path(meta['Source'])
    # Aggregation fixes may reuse coefficient checkpoints only when the
    # complete preparation/evaluation ASTs and all coefficient engines match.
    def definitions(path):
        tree=ast.parse(path.read_text())
        return {node.name:ast.dump(node,include_attributes=False) for node in tree.body
                if isinstance(node,ast.FunctionDef) and node.name in ['prepare','evaluate']}
    assert definitions(Path(B.__file__))==definitions(original/'high_ward_p4_batch.py')
    for name in ['high_ward_coefficient_oracle.py','high_ward_source_oracle.py','high_ward_reverse_functional.py']:
        assert B.sha(Path(__file__).parent/name)==B.sha(original/name)
    expected=manifest_hash(state,B.sha(original/'high_ward_p4_batch.py'));values={};receipts=[]
    pending={rec['Index']:rec for rec in meta['Shards']};start=time.monotonic()
    while pending:
        assert time.monotonic()-start<25*3600,'Coefficient-shard deadline exceeded'
        for index,rec in list(pending.items()):
            path=H/(rec['Label']+'.stdout')
            if not terminal(path):continue
            data,digest=decode(path)
            assert data['Passed'] and data['Shard']==index and data['Shards']==len(meta['Shards'])
            assert data['TargetManifestSHA256']==expected
            for entry in data['Coefficients']:
                i=entry['Index'];mon=tuple(tuple(s) for s in entry['Monomial'])
                assert i%len(meta['Shards'])==index and mon==state['targets'][i] and mon not in values
                assert len(entry['Values'])==len(B.KEYS)
                values[mon]=[B.Q.parse(q) for q in entry['Values']]
            receipts.append(dict(Shard=index,ArchiveSHA256=digest,Completed=len(data['Coefficients'])))
            pending.pop(index)
        B.progress('awaiting-P4-coefficient-shards',CompletedShards=len(receipts),TotalShards=len(meta['Shards']),
                   CompletedProbes=len(values),TotalProbes=len(state['targets']))
        if pending:time.sleep(10)
    assert len(values)==len(state['targets']) and set(values)==set(state['targets'])
    B.save('distributed-input-proof.json',dict(Passed=True,TargetManifestSHA256=expected,Shards=receipts,
         EveryProbeCoveredExactlyOnce=True,NoFailedShardOmitted=True))
    B.finish_projection(state,values)
    result=B.read(S/'result.json');result.update(DistributedShards=len(receipts),
        DistributedInputProofSHA256=B.sha(S/'distributed-input-proof.json'))
    B.save('result.json',result)


def main():
    state=B.prepare();mode=os.environ['WARD_P4_MODE']
    if mode=='shard':shard(state)
    elif mode=='aggregate':aggregate(state)
    else:raise ValueError('Unknown coefficient work mode')
