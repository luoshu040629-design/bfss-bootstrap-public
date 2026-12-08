"""Continue an unsaturated modular rank from verified cached projections.

Ward forms remain coordinates. CRT with a held-out prime is not, by itself,
an exact operator-identity proof or admission of a Ward constraint.
"""
import datetime
import gzip
import hashlib
import json
import os
import pickle
import resource
import traceback
from pathlib import Path

import numpy as np
from su3_full_20261121 import pairing as Pa
from su3_full_20261121.vendor.bfss import reduction as Re

REDUCTION_SHA = 'a2d4a7b36716fa2c8905404a881c8f404ee7a51afd9d226e04f015d4f0d87b1d'
GRAM_PINS = {
    'basis.py': '5ce9cff79798a2bdc71084c815908a3a63940eaeab98bad2c03c0faa7f6952e9',
    'pairing.py': '664fdf6d6f4055dfd04a649a2cff920f0bac617612cd65d806e98f46a4f36550',
}


def digest(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def save(p, d):
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + '.%d.tmp' % os.getpid())
    tmp.write_text(json.dumps(d, indent=2))
    tmp.replace(p)


def dump(p, d):
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + '.%d.tmp' % os.getpid())
    with gzip.open(tmp, 'wb') as f:
        pickle.dump(d, f, protocol=4)
    tmp.replace(p)


def validate_coefficients(a, b, p, rows, rank):
    assert a.shape == b.shape == (rows, rank)
    for matrix in (a, b):
        assert np.issubdtype(matrix.dtype, np.integer)
        assert not np.any(matrix < 0) and not np.any(matrix >= p)


def continue_cached(root, prime_count):
    S = root / 'cached-form-reduction-20261124'
    G = root / 'partial146-modular-stage'
    current_state = S / 'reconstruction-current-state.json'
    save(current_state, dict(Status='checking-current-inputs', Accepted=False,
         PrimeCount=prime_count, SDPReady=False))
    assert 7 <= prime_count <= Re.MAX_PRIMES
    assert digest(Path(Re.__file__)) == REDUCTION_SHA
    inv = json.loads((S / 'form-inventory.json').read_text())
    rank_doc = json.loads((S / 'modular-rank.json').read_text())
    signature = inv['Signature']
    assert rank_doc['Signature'] == signature and not rank_doc['WardConstraintsApplied']
    labels, pivots, rank, K = inv['Labels'], rank_doc['Pivots'], rank_doc['Rank'], rank_doc['K']
    assert K == rank + 64 and K <= inv['K']
    rows = 2 * len(labels)
    assert rank == len(pivots) and pivots == sorted(set(pivots))
    assert all(0 <= i < rows for i in pivots)
    save(current_state, dict(Status='checking-current-inputs', Accepted=False,
         Signature=signature, PrimeCount=prime_count, SDPReady=False))
    ext = root / 'projection-extension-stage-20261124' / ('K%d' % K)
    primes = Pa.primes(prime_count)
    for rel, sha in GRAM_PINS.items():
        assert digest(root / 'source-stage/su3_full_20261121' / rel) == sha

    def report(phase, **kw):
        d = dict(Time=datetime.datetime.now().isoformat(), Phase=phase,
                 JobID=os.environ.get('SLURM_JOB_ID', 'local'), Rank=rank, K=K,
                 PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                 WardConstraintsApplied=False, SDPReady=False, **kw)
        save(S / 'continuation-progress.json', d)
        print(json.dumps(d), flush=True)

    missing = []
    for pi in range(3, prime_count):
        cp = S / ('all-form-coefficients-prime%d.npz' % pi)
        if cp.exists() and cp.with_suffix('.json').exists():
            continue
        for item in inv['Inputs']:
            if item['Kind'] == 'ward':
                name = Path(item['Files'][0]).parent.name
                path = ext / ('prime-%d' % pi) / ('ward-' + name + '.npy')
            else:
                frame = labels[item['Start']]['Frame']
                path = ext / ('prime-%d' % pi) / ('gram-' + frame + '.npy')
            if not path.exists() or not path.with_suffix('.json').exists():
                missing.append(str(path))
    if missing:
        save(S / 'continuation-required-inputs.json', dict(Signature=signature, K=K,
             PrimeCount=prime_count, Missing=missing, SDPReady=False))
        report('awaiting-verified-extension-inputs', MissingFiles=len(missing))
        save(current_state, dict(Status='awaiting-extension-inputs', Accepted=False,
             Signature=signature, PrimeCount=prime_count, SDPReady=False))
        return False

    for pi in range(3, prime_count):
        cp = S / ('all-form-coefficients-prime%d.npz' % pi)
        if cp.exists() and cp.with_suffix('.json').exists():
            continue
        report('assembling-additional-prime', PrimeIndex=pi)
        arr = np.zeros((len(labels), 4, K), dtype=np.int32)
        arr[inv['IdentityForm'], 0, :] = 1
        for item in inv['Inputs']:
            lo, count = item['Start'], item['Count']
            if item['Kind'] == 'ward':
                label_path = Path(item['Files'][0]).parent / 'labels.json'
                info = json.loads(label_path.read_text())
                expected_signature = info['Signature']
                path = ext / ('prime-%d' % pi) / ('ward-' + label_path.parent.name + '.npy')
                shape = (count, 4, K)
            else:
                frame = labels[lo]['Frame']
                expected_signature = hashlib.sha256(json.dumps(dict(Frame=frame,
                    ManifestSHA256=digest(G / 'manifest.json'), Pins=GRAM_PINS, Seed=20261121),
                    sort_keys=True).encode()).hexdigest()
                path = ext / ('prime-%d' % pi) / ('gram-' + frame + '.npy')
                shape = (count, 2, K)
            meta = json.loads(path.with_suffix('.json').read_text())
            assert meta['Signature'] == expected_signature and meta['DataSHA256'] == digest(path)
            assert meta['K'] == meta['CompletedFunctionals'] == K and meta['Seed'] == 20261121
            assert meta['PrimeIndex'] == pi and list(meta['Prime']) == list(primes[pi])
            data = np.load(path, mmap_mode='r', allow_pickle=False)
            assert data.shape == shape and data.dtype == np.int32
            assert not np.any(data < 0) and not np.any(data >= primes[pi][0])
            if item['Kind'] == 'ward':
                arr[lo:lo + count] = data
            else:
                arr[lo:lo + count, 0] = data[:, 0]
                arr[lo:lo + count, 2] = data[:, 1]
        views = Re._images([arr], [primes[pi]], K)[0]
        del arr
        report('verifying-ordered-pivots', PrimeIndex=pi)
        assert all(Re._pivots(v, primes[pi][0])[0] == pivots for v in views)
        report('computing-complete-back-map', PrimeIndex=pi)
        a, b = Re._coefficients(views, primes[pi], pivots, np.arange(rows), list(range(rank)),
                               np.random.default_rng(20261122))
        validate_coefficients(a, b, primes[pi][0], rows, rank)
        tmp = cp.with_name(cp.name + '.%d.tmp' % os.getpid())
        with tmp.open('wb') as f:
            np.savez_compressed(f, Rational=a, Sqrt2=b)
        tmp.replace(cp)
        save(cp.with_suffix('.json'), dict(PrimeIndex=pi, Prime=primes[pi], K=K,
             Rank=rank, Signature=signature, SHA256=digest(cp)))
        del views, a, b

    residues, records = [], []
    for pi in range(prime_count):
        path = S / ('all-form-coefficients-prime%d.npz' % pi)
        meta = json.loads(path.with_suffix('.json').read_text())
        assert meta['Signature'] == signature and meta['SHA256'] == digest(path)
        assert meta['K'] == K and meta['Rank'] == rank and meta['PrimeIndex'] == pi
        assert list(meta['Prime']) == list(primes[pi])
        with np.load(path, allow_pickle=False) as data:
            a, b = data['Rational'], data['Sqrt2']
        validate_coefficients(a, b, primes[pi][0], rows, rank)
        assert np.array_equal(a[pivots], np.eye(rank, dtype=a.dtype)) and not b[pivots].any()
        residues.append((a, b))
        records.append(meta)
    batch_id = hashlib.sha256(json.dumps(records, sort_keys=True).encode()).hexdigest()
    destination = S / ('crt-' + batch_id[:16])
    chunks = []
    for start in range(0, rows, 256):
        stop = min(rows, start + 256)
        path = destination / ('rows-%d-%d.pkl.gz' % (start, stop))
        meta_path = path.with_suffix('.json')
        if path.exists() and meta_path.exists():
            meta = json.loads(meta_path.read_text())
            assert meta['BatchID'] == batch_id and meta['SHA256'] == digest(path)
        else:
            report('CRT-rational-reconstruction', RowRange=[start, stop], Rows=rows,
                   HeldOutPrimeIndex=prime_count - 1)
            exact = Re._reconstruct([(a[start:stop], b[start:stop]) for a, b in residues],
                                    [p[0] for p in primes])
            if exact is None:
                nxt = min(Re.MAX_PRIMES, prime_count + 4)
                request = dict(Reason='CRT-reconstruction-not-yet-verified', Signature=signature,
                    KRequired=K, ExistingPrimes=list(range(prime_count)),
                    PrimesRequired=list(range(prime_count, nxt)), HeldOutPrimeIndex=nxt - 1,
                    MaximumPrimesReached=prime_count == Re.MAX_PRIMES, FailedRowRange=[start, stop])
                save(S / 'projection-extension-request.json', request)
                save(current_state, dict(Status='held-out-verification-not-passed', Accepted=False,
                     Signature=signature, BatchID=batch_id, PrimeCount=prime_count, SDPReady=False))
                report('needs-more-CRT-primes', **request)
                return False
            dump(path, dict(RowStart=start, RowStop=stop, Coefficients=exact,
                           Signature=signature, BatchID=batch_id))
            meta = dict(RowStart=start, RowStop=stop, BatchID=batch_id, SHA256=digest(path),
                        NonzeroPairs=len(exact))
            save(meta_path, meta)
        chunks.append(dict(Path=str(path), **meta))
    result = dict(Signature=signature, BatchID=batch_id, Rank=rank, RealForms=rows,
        PrimeCount=prime_count, HeldOutPrimeIndex=prime_count - 1, Chunks=chunks,
        PrimeCoefficientArtifacts=records,
        RationalReconstructionComplete=True, HeldOutPrimeVerified=True,
        ExactOperatorRelationsProven=False, ExactRankProven=False,
        WardConstraintsApplied=False, DomainAdmissionPending=True, SDPReady=False,
        Next='exact relation/equivalence verification, Ward admission, then common-kernel proof')
    archive = destination / 'reconstruction.json'
    save(archive, result)
    save(S / 'reconstruction.json', result)
    save(current_state, dict(Status='current-batch-held-out-verified', Accepted=True,
         Signature=signature, BatchID=batch_id, PrimeCount=prime_count,
         Result=str(archive), SHA256=digest(archive),
         AcceptanceScope='symbolic coefficient reconstruction only', SDPReady=False))
    report('CRT-and-held-out-validation-complete', PrimeCount=prime_count)
    return True


if __name__ == '__main__':
    root = Path(os.environ['SU3_ROOT'])
    try:
        import fcntl
        stage = root / 'cached-form-reduction-20261124'
        with (stage / 'continuation.lock').open('a+') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise SystemExit(75)
            continue_cached(root, int(os.environ.get('CRT_PRIME_COUNT', '7')))
    except Exception:
        error = traceback.format_exc()
        save(root / 'cached-form-reduction-20261124/continuation-failure.json',
             dict(JobID=os.environ.get('SLURM_JOB_ID'), Error=error))
        raise
