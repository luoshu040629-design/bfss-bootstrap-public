"""Audit physical Gram pencils and native X at the frozen 200-iteration state."""
import fcntl, gzip, hashlib, json, os, resource, time, traceback
from pathlib import Path
from flint import arb, ctx
from kmm7_packed_common_v1 import read, save, sha
from kmm7_gram_audit_lib_v1 import coefficient, matrix, ldl, self_test
from kmm7_checkpoint_integrity_v1 import canonical_x

ctx.prec = 2048
assert self_test()
resource.setrlimit(resource.RLIMIT_AS, (32*1024**3, 32*1024**3))
plan = read(os.environ['KMM7_GRAM_AUDIT_PLAN'])
model = read(plan['Model'])
proof = read(plan['SourceProof'])
layout = read(plan['Layout'])
root = Path(plan['AuditRoot'])
rank = int(os.environ.get('SLURM_PROCID', '0'))
start = time.monotonic()
assert sha(plan['Model']) == plan['ModelSHA256'] == proof['ModelSHA256']
assert proof['Passed'] and proof['SourceJobID']==plan['SourceJobID']
generation=proof['Generation']
assert generation==plan['SourceGeneration']
source = Path(plan['SourceCheckpoint'])
assert sha(source/'checkpoint.json') == proof['MetadataSHA256']
first_name='checkpoint_%d_0'%generation
raw = (source/first_name).read_bytes()
assert hashlib.sha256(raw).hexdigest() == proof['Files'][first_name]
x, _ = matrix(raw)
assert x[:2] == (5338, 1)
x = x[2]
prefix_hash = hashlib.sha256(raw[:16+5338*92]).hexdigest()
canonical_hash=canonical_x(raw,5338)
del raw


def status(stage, **kw):
    save(root/'logs'/('%d.json' % rank), dict(Stage=stage, Rank=rank, Seconds=time.monotonic()-start, **kw))


def native_x(block):
    group = next(int(k) for k, ids in layout['Nodes'].items() if block in ids)
    ids = layout['Nodes'][str(group)]
    order = model['Orders'][block]
    out = [[None for _ in range(order)] for _ in range(order)]
    for local in range(16):
        name = 'checkpoint_%d_%d' % (generation,group*16+local)
        raw = (source/name).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == proof['Files'][name]
        assert hashlib.sha256(raw[:16+5338*92]).hexdigest() == prefix_hash or canonical_x(raw,5338)==canonical_hash
        _, offset = matrix(raw, decode=False)
        rr, cc = local % 4, local // 4
        for kind in ['X', 'Y']:
            for b in ids:
                n = model['Orders'][b]
                rows, cols = list(range(rr, n, 4)), list(range(cc, n, 4))
                value, offset = matrix(raw, offset, decode=kind=='X' and b==block)
                assert value[:2] == (len(rows), len(cols))
                if kind == 'X' and b == block:
                    for i, gi in enumerate(rows):
                        for j, gj in enumerate(cols):
                            assert out[gi][gj] is None
                            out[gi][gj] = value[2][i*len(cols)+j]
        assert offset == len(raw)
    assert all(v is not None for row in out for v in row)
    for i in range(order):
        for j in range(i):
            out[i][j] = out[j][i] = (out[i][j]+out[j][i])/2
    return out


try:
    critical = [79, 83, 88, 147]
    ordered = [critical[rank % 4]] + [i for i in range(348) if i not in critical] + critical
    for block in ordered:
        target = root/'results'/('%03d.json' % block)
        with target.with_suffix('.lock').open('a') as lock:
            try: fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError: continue
            if target.exists(): continue
            record = model['BlockRecords'][block]
            n = record['SolverOrder']
            status('reconstructing-native-X', Block=block)
            X = native_x(block)
            xpos = ldl(X)
            save(root/'native-X'/('%03d.json' % block), dict(Block=block, NativeXPSD=xpos))
            status('reading-exact-pencil', Block=block, Records=record.get('Records'))
            assert sha(record['ExactPath']) == record['ExactSHA256']
            with gzip.open(record['ExactPath'], 'rt') as stream: data = json.load(stream)
            assert data['Order'] == n
            gram = [[arb(0) for _ in range(n)] for _ in range(n)]
            terms = 0
            for i, j, entries in data['Entries']:
                value = arb(0)
                for k, pair in entries:
                    assert 0 <= k <= 5338
                    if k:
                        value += coefficient(*pair) * x[k-1]
                    terms += 1
                gram[i][j] = gram[j][i] = value
            del data
            assert sha(record['ConstantsPath']) == record['ConstantsSHA256']
            with gzip.open(record['ConstantsPath'], 'rt') as stream: constants = json.load(stream)
            assert constants['Order'] == n
            for i, j, pair in constants['Entries']:
                gram[i][j] += coefficient(*pair)
                if i != j: gram[j][i] = gram[i][j]
            residual = max(((gram[i][j]-X[i][j]).abs_upper() for i in range(n) for j in range(n)), default=arb(0))
            status('checking-physical-Gram', Block=block, ReplayResidual=residual.str(60))
            # Exact rational/sqrt(2) replay should agree with the rounded native pencil.
            agrees = bool(residual <= 2*arb(plan['NativePrimalError']) + arb('1e-100'))
            result = dict(Passed=True, Point=plan['Point'], SourceJobID=plan['SourceJobID'],
                SourceLastLoggedIteration=plan['SourceLastLoggedIteration'], SourceGeneration=generation, Block=block,
                OriginalBlock=record['OriginalBlockIndex'], Order=n,
                NativeXPSD=xpos, PhysicalGramPSD=ldl(gram),
                ReplayResidualUpper=residual.str(90), NativeResidualScaleAgrees=agrees,
                ModelSHA256=plan['ModelSHA256'], ExactPencilSHA256=record['ExactSHA256'],
                PointConstantsSHA256=record['ConstantsSHA256'], IntervalBits=2048,
                InputCheckpointPrecisionBits=512, ExactVariableSource=True,
                TauRemoved=True, TraceCapRemoved=True, Terms=terms,
                NumericBoundCertified=False, Seconds=time.monotonic()-start)
            save(target, result)
            status('block-complete', Block=block,
                   Negative=bool(result['PhysicalGramPSD']['NegativeRayleighCertified']), ReplayAgrees=agrees)
    status('worker-complete')
except BaseException:
    save(root/'logs'/('%d.error.json' % rank), dict(Error=traceback.format_exc()))
    raise
