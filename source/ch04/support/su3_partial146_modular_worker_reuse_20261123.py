"""Common-K modular projection worker for the partial SU(3) branch.

It follows the public SU(2) compiler pattern: keep modular evaluations, do
rank/CRT reconstruction later, and never expand the full exact triangle here.
"""
from fractions import Fraction as Fr
import gzip, hashlib, json, os, pickle, resource, time, traceback
from pathlib import Path
from collections import defaultdict
import numpy as np
from su3_full_20261121 import basis as B, pairing as Pa


def atomic(path, obj):
    tmp = path.with_name(path.name + '.%d.tmp' % os.getpid())
    tmp.write_text(json.dumps(obj, separators=(',', ':'))); tmp.replace(path)


def calibration():
    for k in 'xpf':
        B.action()[k]['pair'] = [(a / 3, b / 3) for a, b in B.action()[k]['pair']]


def load_pair(root, task):
    source = root / 'source-stage'; frameid = task['frame_id']
    with gzip.open(source / 'frames' / (frameid + '.pkl.gz'), 'rb') as f: frame = pickle.loads(f.read())
    polys = []
    for t in task['basis_tasks']:
        if t['weight'] != task['weight']: continue
        with gzip.open(root / 'sectors' / (t['id'] + '.json.gz'), 'rt') as f: data = json.load(f)
        for v in data['vectors']:
            polys.append({tuple(map(tuple, data['monomials'][int(j)])): (Fr(q[0]), Fr(q[1])) for j, q in v.items()})
    assert len(polys) == task['order'], (task['frame_id'], len(polys), task['order'])
    irr = frame['irrep']; comps = [irr.components(p) for p in polys]
    return Pa.Pairing([[Pa.dagger(p) for p in cp] for cp in comps], comps, irr)


def project_block(pair, primes, K=2048, width=256):
    # Upper-triangle packing matches gram-stage worker: (real, imaginary).
    pairs = [(i, j) for i in range(pair.shape[0]) for j in range(i, pair.shape[1])]
    out = []
    for prime in primes:
        fun = Pa.Functionals(prime, K, 20261121)
        p, ip = fun.p, fun.ip; inv2 = pow(2, -1, p); inv2i = pow(2 * ip, -1, p)
        arr = np.empty((len(pairs), 2, K), dtype=np.int32)
        for j0 in range(0, K, width):
            js = range(j0, min(K, j0 + width)); values = pair.evaluate(fun, js)
            packed = []
            for i, j in pairs:
                packed.append(np.stack(((values[i, j] + values[j, i]) * inv2 % p,
                                        (values[i, j] - values[j, i]) * inv2i % p)))
            arr[:, :, j0:min(K, j0 + width)] = np.asarray(packed, dtype=np.int32)
        out.append((prime, arr))
    return pairs, out


def main():
    root = Path(__file__).resolve().parents[1]; stage = root / 'partial146-modular-stage'
    manifest = json.loads((stage / 'manifest.json').read_text()); job = os.environ.get('SLURM_JOB_ID', 'local')
    for d in ('claims', 'completed', 'failures', 'projections', 'workers'): (stage / d).mkdir(exist_ok=True)
    def progress(phase, **extra):
        atomic(stage / 'workers' / (job + '.json'), dict(JobID=job, Phase=phase,
              PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, **extra))
    calibration(); tasks = [t for t in manifest.get('tasks', []) if t['frame_id'] in set(manifest.get('ReprojectNow', []))]
    for task in sorted(tasks, key=lambda t: t['order']):
        key = 'gram-' + task['frame_id']; marker = stage / 'completed' / (key + '.json')
        if marker.exists(): continue
        claim = stage / 'claims' / (key + '.json')
        try:
            with claim.open('x') as f: json.dump({'JobID': job, 'Task': task}, f)
        except FileExistsError: continue
        t0 = time.monotonic(); progress('building-pairing-for-common-K', Task=task)
        try:
            # Reuse the identical normalized component cache produced by the full Gram worker.
            cache = root / 'gram-stage' / 'component-cache' / (key + '.pkl.gz')
            if cache.exists():
                source = root / 'source-stage'; frameid = task['frame_id']
                with gzip.open(source / 'frames' / (frameid + '.pkl.gz'), 'rb') as f: frame = pickle.loads(f.read())
                polys = []
                for t in task['basis_tasks']:
                    if t['weight'] != task['weight']: continue
                    with gzip.open(root / 'sectors' / (t['id'] + '.json.gz'), 'rt') as f: data = json.load(f)
                    for v in data['vectors']:
                        polys.append({tuple(map(tuple, data['monomials'][int(j)])): (Fr(q[0]), Fr(q[1])) for j, q in v.items()})
                irr = frame['irrep']
                with gzip.open(cache, 'rb') as f: comps = pickle.load(f)
                assert len(comps) == len(polys) == task['order'], (key, len(comps), len(polys), task['order'])
                pair = Pa.Pairing([[Pa.dagger(p) for p in cp] for cp in comps], comps, irr)
                progress('loaded-full-gram-component-cache', Task=task, Cache=str(cache), K=2048)
            else:
                pair = load_pair(root, task)
            progress('projecting-common-K', Task=task, K=2048)
            pairs, projected = project_block(pair, Pa.primes(3), K=2048)
            meta=[]
            for pi, (prime, arr) in enumerate(projected):
                path = stage / 'projections' / (key + '.prime%d.npy' % pi); tmp = path.with_suffix('.tmp')
                with tmp.open('wb') as f: np.save(f, arr, allow_pickle=False)
                tmp.replace(path); meta.append({'Shape': list(arr.shape), 'Prime': list(prime),
                    'SHA256': hashlib.sha256(path.read_bytes()).hexdigest()})
            atomic(marker, {'Task': task, 'Rows': [{'Index': i} for i, _ in pairs],
                'Projections': meta, 'Functionals': 2048, 'Seconds': time.monotonic()-t0,
                'Method': 'common-K modular projection', 'ExactTriangleExpanded': False})
            claim.unlink(); progress('common-K-projection-complete', Task=task, Seconds=time.monotonic()-t0)
        except Exception:
            atomic(stage / 'failures' / (key + '.json'), {'JobID': job, 'Task': task, 'Error': traceback.format_exc()}); progress('projection-failed', Task=task)


if __name__ == '__main__': main()
