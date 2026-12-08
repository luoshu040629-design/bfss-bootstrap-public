"""Offline algebraic and source checks; no scheduler, solver, or large inputs."""
import ast
import gzip
import hashlib
import importlib.util
import json
import struct
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RESULTS = ROOT / 'results/ch04/su3_level10_finite_norm'
ZERO = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def q(value):
    assert len(value) == 2
    return tuple(Fraction(x) for x in value)


def mul(a, b):
    return a[0]*b[0] + 2*a[1]*b[1], a[0]*b[1] + a[1]*b[0]


def load_pure(relative, name):
    spec = importlib.util.spec_from_file_location(name, HERE / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def source_checks():
    provenance = read(HERE / 'source-provenance.json')
    workers = HERE / 'workers'
    local_modules = {p.stem for p in workers.glob('*.py')}
    for record in provenance['Files']:
        path = ROOT / record['path']
        assert path.resolve().is_relative_to(ROOT.resolve())
        assert path.stat().st_size == record['bytes'] and sha(path) == record['sha256'], record['path']
        if path.suffix != '.py':
            continue
        tree = ast.parse(path.read_text(encoding='utf-8-sig'), filename=str(path))
        if path.parent != workers:
            continue
        for node in ast.walk(tree):
            names = ([a.name.split('.')[0] for a in node.names] if isinstance(node, ast.Import)
                     else [(node.module or '').split('.')[0]] if isinstance(node, ast.ImportFrom) else [])
            for name in names:
                if name in local_modules:
                    assert (workers / (name + '.py')).is_file()
                else:
                    assert name in sys.stdlib_module_names or name == 'flint', name
    return len(provenance['Files'])


def tail_checks():
    retained = read(RESULTS / 'retained-row-maps.json')
    compact = read(RESULTS / 'tail-kernel-review-compact.json')
    validation = read(RESULTS / 'tail-kernel-validation.json')
    archive = RESULTS / 'tail-kernel-review-compact.json.gz'
    assert retained['CompactArchiveSHA256'] == sha(archive)
    assert gzip.decompress(archive.read_bytes()) == (RESULTS / 'tail-kernel-review-compact.json').read_bytes()
    assert retained['VerifiedRemoteKernelMapsSHA256'] == validation['TailKernelMapsSHA256']
    maps = retained['Maps']
    assert len(maps) == 18
    compact_maps = {m['SectorID']: m for m in compact['Maps']}
    for mapping in maps:
        n = mapping['OriginalRows']
        pivot = mapping['PivotRowOneBased'] - 1
        t = [q(v) for v in mapping['TailFunctional']]
        assert len(t) == n and t[pivot] == ONE
        assert mapping['TailRank'] == 1 and mapping['RetainedRows'] == n - 1
        assert compact_maps[mapping['SectorID']]['TailFunctional'] == mapping['TailFunctional']
        rows = mapping['RetainedRowMap']
        assert len(rows) == n - 1
        for j, row in zip((j for j in range(n) if j != pivot), rows):
            row = [q(v) for v in row]
            expected = [ZERO] * n
            expected[j] = ONE
            expected[pivot] = tuple(-x for x in t[j])
            assert row == expected
            products = [mul(a, b) for a, b in zip(row, t)]
            assert tuple(sum(v[k] for v in products) for k in (0, 1)) == ZERO
        # The identity columns outside the pivot also prove independence.
    assert validation['Passed'] and validation['AllKnownWardNullsInsideFiniteNormSpace']
    assert validation['OriginalRows'] - len(maps) == validation['FiniteNormRows'] == 4945
    assert validation['FiveXRowsBefore'] - len(maps) == validation['FiveXRowsAfter'] == 700
    assert validation['FiniteNormRows'] - validation['KnownWardNullity'] == 4829
    assert validation['OriginalBlocks'] - len(validation['RemovedBlocks']) == 348
    arithmetic = load_pure('tail/tail_kernel.py', 'release_tail_arithmetic')
    a = (Fraction(7, 3), Fraction(-2, 5))
    assert arithmetic.mul(a, arithmetic.inv(a)) == ONE
    return len(maps)


def dimension_checks():
    data = read(RESULTS / 'finite-form-build-summary.json')
    basis = data['Build']['coordinate-basis.json']
    equivalence = data['Build']['coordinate-equivalence.json']
    ward = data['Build']['export/ward.json']
    inverse = data['Build']['chosen-inverse.json']
    assert basis['Passed'] and basis['RawMoments'] == 6654
    assert basis['FormRank'] == 6652 and basis['InvisibleMomentGaugeDimension'] == 2
    assert ward['Rows'] == 13014 and ward['ExactWardRank'] == basis['WardRank'] == 1312
    assert basis['FormRank'] - basis['WardRank'] - 2 == basis['PhysicalVariables'] == 5338
    assert equivalence['AllFiniteFormsGaugeIndependent']
    assert equivalence['AllFiniteGramFormsExactlyReexpressed']
    assert equivalence['AllFiniteWardRowsCertifiedByExactSpan']
    assert inverse['ExactCoordinateRightInverseVerified']
    for item in (equivalence, ward, inverse):
        assert item['BasisSHA256'] == basis['BasisSHA256']
    model = data['Model']
    assert model['Variables'] == 5338 and model['Blocks'] == 348
    assert model['TauRemoved'] and model['TraceCapRemoved'] and model['Uncapped']
    assert model['PhysicalKOneBasedIndex'] == 1
    assert data['Scale']['PSDRealBlocks'] == 348 and data['Scale']['MaxRealBlockOrder'] == 188


def rejected(function):
    try:
        function()
    except (AssertionError, ValueError):
        return
    raise AssertionError('invalid input was not rejected')


def objective_checks():
    contract = load_pure('workers/kmm7_maximum_contract_v1.py', 'release_objective_contract')
    with tempfile.TemporaryDirectory(prefix='bfss-release-') as temporary:
        directory = Path(temporary)
        orders = [1] * 348
        paths = []
        for phase, sign in [('min', 1), ('max', -1)]:
            header = directory / (phase + '.gz')
            with gzip.open(header, 'wt') as stream:
                stream.write('* sdpb.objectiveConst 0\n5338\n348\n' +
                             ' '.join(map(str, orders)) + '\n' +
                             ' '.join([str(sign)] + ['0'] * 5337) + '\n')
            model = dict(Passed=True, Point='0.335', Variables=5338, Blocks=348,
                         TauRemoved=True, TraceCapRemoved=True, PhysicalKOneBasedIndex=1,
                         Orders=orders, ObjectiveSign=sign, Objective=phase,
                         Header=dict(Path=str(header), SHA256=sha(header)))
            path = directory / (phase + '.json')
            path.write_text(json.dumps(model), encoding='utf-8')
            paths.append(path)
        assert contract.model_pair(*paths)['OnlyPhysicalKObjectiveReversed']
        bad = read(paths[1])
        bad['Orders'][0] = 2
        paths[1].write_text(json.dumps(bad), encoding='utf-8')
        rejected(lambda: contract.model_pair(*paths))


def checkpoint_checks():
    decoder = load_pure('workers/kmm7_checkpoint_integrity_v1.py', 'release_checkpoint_decoder')
    def scalar(size, exponent, mantissa):
        return struct.pack('<iq', size, exponent) + mantissa.to_bytes(80, 'little')
    # Equivalent GMP limb encodings must give the same canonical coordinate hash.
    a = struct.pack('<qq', 1, 1) + scalar(1, 1, 3)
    b = struct.pack('<qq', 1, 1) + scalar(2, 1, 3 << 64)
    assert decoder.canonical_x(a, 1) == decoder.canonical_x(b, 1)
    c = struct.pack('<qq', 1, 1) + scalar(-1, 1, 3)
    assert decoder.canonical_x(a, 1) != decoder.canonical_x(c, 1)
    rejected(lambda: decoder.canonical_x(a, 2))
    rejected(lambda: decoder.scalar(scalar(11, 1, 1), 0))


if __name__ == '__main__':
    sources = source_checks()
    maps = tail_checks()
    dimension_checks()
    objective_checks()
    checkpoint_checks()
    print(json.dumps(dict(Passed=True, SourceAndEvidenceFiles=sources, ExactTailMaps=maps,
                          PhysicalVariables=5338, PSDBlocks=348,
                          ObjectiveReversalChecked=True, NativeCheckpointContractsChecked=True,
                          SolverRun=False, NumericalBoundCertified=False), indent=2))
