"""Read-only, exact-rank witnesses for each fixed-radius Gram pencil.

A nonzero minor over a good residue field proves zero common kernel in
characteristic zero. A deficient residue rank is reported as unresolved;
it is never used to delete a direction or alter an SDP.
"""
from fractions import Fraction as F


def qmod(q, prime, sqrt2):
    a, b = map(F, q)
    assert a.denominator % prime and b.denominator % prime
    return (a.numerator * pow(a.denominator, -1, prime) +
            b.numerator * pow(b.denominator, -1, prime) * sqrt2) % prime


def determinant_mod(matrix, prime):
    a = [[int(x) % prime for x in row] for row in matrix]
    n = len(a)
    assert all(len(row) == n for row in a)
    out = 1
    for j in range(n):
        pivot = next((i for i in range(j, n) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            out = -out
        value = a[j][j]
        out = out * value % prime
        inv = pow(value, -1, prime)
        for i in range(j + 1, n):
            factor = a[i][j] * inv % prime
            if factor:
                a[i] = [(x - factor * y) % prime for x, y in zip(a[i], a[j])]
    return out % prime


def check_block(block, prime, sqrt2):
    """block is a real symmetric affine SDP block (dimension, entries)."""
    n, entries = block
    assert n > 0 and (sqrt2 * sqrt2 - 2) % prime == 0
    matrices = {}
    for (i, j), (constant, linear) in entries.items():
        assert 0 <= i <= j < n
        for key, q in [(-1, constant)] + list(linear.items()):
            value = qmod(q, prime, sqrt2)
            if not value:
                continue
            matrix = matrices.setdefault(key, [[0] * n for _ in range(n)])
            matrix[i][j] = (matrix[i][j] + value) % prime
            if i != j:
                matrix[j][i] = (matrix[j][i] + value) % prime
    # Stream coefficient-matrix rows, retaining original rows for the witness.
    echelon, originals, labels = {}, [], []
    for key in sorted(matrices):
        for row_index, original in enumerate(matrices[key]):
            row = list(original)
            for pivot in sorted(echelon):
                factor = row[pivot]
                if factor:
                    row = [(x - factor * y) % prime for x, y in zip(row, echelon[pivot])]
            pivot = next((j for j, x in enumerate(row) if x), None)
            if pivot is None:
                continue
            inv = pow(row[pivot], -1, prime)
            echelon[pivot] = [x * inv % prime for x in row]
            originals.append(list(original))
            labels.append([int(key), row_index])
            if len(echelon) == n:
                det = determinant_mod(originals, prime)
                assert det
                return dict(CommonKernelZeroProven=True, Dimension=n,
                            ExactStackRank=n, Prime=prime, SqrtTwo=sqrt2,
                            NonzeroMinorDeterminant=det, MinorRows=labels,
                            MinorResidues=originals, DenominatorsInvertible=True)
    return dict(CommonKernelZeroProven=False, Dimension=n,
                ModularRank=len(echelon), Prime=prime, SqrtTwo=sqrt2,
                DeficientRankIsNotAnExactKernelProof=True)


def main():
    import datetime, gzip, hashlib, json, os, pickle, traceback
    from pathlib import Path
    from su3_full_20261121.vendor.bfss import pairing
    cfg = json.loads(Path(os.environ['SU3_FIXED_KERNEL_CONFIG']).read_text())
    directory = Path(cfg['Directory'])

    def save(name, value):
        path = directory / name
        tmp = path.with_suffix('.tmp')
        tmp.write_text(json.dumps(value, indent=2))
        tmp.replace(path)

    def report(phase, **extra):
        value = dict(Time=datetime.datetime.now().isoformat(),
                     JobID=os.environ['SLURM_JOB_ID'], Phase=phase,
                     OriginalSDPsUnchanged=True, **extra)
        save('progress.json', value)
        print(json.dumps(value), flush=True)

    try:
        for path, sha in cfg['SourcePins'].items():
            assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == sha
        prime, _, sqrt2 = map(int, pairing.primes(1)[0])
        results = []
        for task in cfg['Tasks']:
            models = []
            for model in task['Models']:
                path = Path(model['Artifact'])
                assert hashlib.sha256(path.read_bytes()).hexdigest() == model['SHA256']
                with gzip.open(path, 'rb') as stream:
                    models.append(pickle.load(stream))
            assert models[0].blocks == models[1].blocks
            assert len(models[0].blocks) == 146 and len(models[0].coordinates) == 417
            proofs = []
            for index, block in enumerate(models[0].blocks):
                proof = check_block(block, prime, sqrt2)
                proof['BlockIndex'] = index
                proofs.append(proof)
                if (index + 1) % 10 == 0 or index == 145:
                    report('checking-fixed-pencil-common-kernels', FixedX2=task['FixedX2'],
                           BlocksChecked=index + 1, TotalBlocks=146)
            result = dict(FixedX2=task['FixedX2'], Blocks=146, Coordinates=417,
                          LowerUpperPencilsExactlyEqual=True, Models=task['Models'],
                          AllCommonKernelsZeroProven=all(p['CommonKernelZeroProven'] for p in proofs),
                          Proofs=proofs)
            save('proof-x' + task['FixedX2'].replace('.', 'p') + '.json', result)
            results.append({k: v for k, v in result.items() if k != 'Proofs'})
            save('result.json', dict(Complete=False, Tasks=results, OriginalSDPsUnchanged=True))
        summary = dict(Complete=True, Tasks=results,
                       AllFixedPencilsHaveZeroCommonKernel=all(t['AllCommonKernelsZeroProven'] for t in results),
                       OriginalSDPsUnchanged=True, DirectionsRemoved=0,
                       DoesNotProveMinimalFeasibleFace=True, DoesNotProveBoundedness=True,
                       PhysicalCertificate=False, SourcePins=cfg['SourcePins'])
        save('result.json', summary)
        report('fixed-pencil-common-kernel-audit-complete',
               AllPassed=summary['AllFixedPencilsHaveZeroCommonKernel'])
    except Exception:
        save('failure.json', dict(Error=traceback.format_exc()))
        raise


if __name__ == '__main__':
    main()
