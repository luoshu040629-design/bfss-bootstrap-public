"""Solve a C projection in split finite fields, reconstruct, and replay every row."""

import argparse
from collections import OrderedDict
from fractions import Fraction
from functools import lru_cache, reduce
import gzip
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.sparse import csc_matrix

import higher_exact_component as exact


def radical_product(a, b):
    divisor = math.gcd(a, b)
    return (a // divisor) * (b // divisor)


class RadicalField:
    def __init__(self, radicands, entries):
        self.basis = []
        self.leading = {}
        for root in sorted(radicands):
            remainder, _ = self.reduce(root)
            if remainder != 1:
                index = len(self.basis)
                self.basis.append(remainder)
                self.leading[exact.E.factor(remainder)[-1]] = (remainder, 1 << index)
        self.coordinates = {}
        degree = 1 << len(self.basis)
        if 4 * max(1, entries) * degree > 512 * 1024**2:
            raise ValueError('finite-field coefficient images exceed the canary memory budget')
        for mask in range(degree):
            selected = [d for i, d in enumerate(self.basis) if mask & (1 << i)]
            raw = math.prod(selected)
            root = reduce(radical_product, selected, 1)
            self.coordinates[root] = (mask, math.isqrt(raw // root))

    def reduce(self, root):
        mask = 0
        for prime in sorted(self.leading, reverse=True):
            if root % prime == 0:
                radicand, bit = self.leading[prime]
                root = radical_product(root, radicand)
                mask ^= bit
        return root, mask

    def roots(self, prime):
        base_roots = [exact.E.sqrt_mod(d, prime) for d in self.basis]
        return {
            d: math.prod(r for i, r in enumerate(base_roots) if mask & (1 << i))
            * pow(scale, -1, prime) % prime
            for d, (mask, scale) in self.coordinates.items()
        }


def finite_primes(basis):
    for p in range(1048573, 10000, -2):
        if p % 8 == 1 and exact.E.prime(p) and all(
            pow(d, (p - 1) // 2, p) == 1 for d in basis
        ):
            yield p


def rational_primes():
    for prime in range((1 << 28) - 1, 1 << 27, -2):
        if exact.E.prime(prime):
            yield prime


def mod_multiply(left, right, prime):
    # Every float64 dot product below is an exact integer smaller than 2**53.
    result = np.zeros((left.shape[0], right.shape[1]), dtype=np.int64)
    for start in range(0, left.shape[1], 8192):
        section = slice(start, start + 8192)
        value = left[:, section].astype(np.float64) @ right[section].astype(np.float64)
        result = (result + value.astype(np.int64)) % prime
    return result


def solve_unit_upper(matrix, target, prime):
    result = target.copy()
    for stop in range(len(matrix), 0, -64):
        begin = max(0, stop - 64)
        for row in range(stop - 1, begin - 1, -1):
            result[begin:row] = (
                result[begin:row] - matrix[begin:row, row, None] * result[row]
            ) % prime
        result[:begin] = (
            result[:begin] - mod_multiply(matrix[:begin, begin:stop], result[begin:stop], prime)
        ) % prime
    return result


def ratrec(value, modulus):
    bound = math.isqrt(modulus // 2)
    r0, r1, t0, t1 = modulus, value, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1, t0, t1 = r1, r0 - q * r1, t1, t0 - q * t1
    if t1 and abs(t1) <= bound and math.gcd(r1, t1) == 1:
        return Fraction(r1, t1)
    return None


def triangle_from_file(path):
    with path.open() as stream:
        for line in stream:
            row = json.loads(line)
            yield (row['Pivot'],
                   {j: exact.E.decode(a) for j, a in row['HighTerms']},
                   exact.decode_rhs(row['PolynomialRHS']))


def decompose_triangle(rows):
    # A coordinate's tag represents the square class of its radical unit.
    parent = {}
    weight = {}

    def find(key):
        trail = []
        while key in parent:
            trail.append(key)
            key = parent[key]
        tag = 1
        for node in reversed(trail):
            tag = radical_product(tag, weight[node])
            parent[node], weight[node] = key, tag
        return key, tag

    keys, pivots = set(), []
    for pivot, high, _ in rows:
        pivots.append(pivot)
        keys.update(high)
        for key, coefficient in high.items():
            assert len(coefficient) == 1, ('nonhomogeneous triangular coefficient', pivot, key)
            radical = next(iter(coefficient))
            left, a = find(pivot)
            right, b = find(key)
            tag = radical_product(radical, radical_product(a, b))
            if left == right:
                assert tag == 1, ('inconsistent radical grading', pivot, key)
            else:
                parent[right], weight[right] = left, tag
    assert pivots == sorted(set(pivots))
    return {key: find(key)[1] for key in keys}, pivots


def use_radical_units(radical, coefficient, numerator, denominator):
    first = math.gcd(radical, numerator)
    combined = (radical // first) * (numerator // first)
    second = math.gcd(combined, denominator)
    return (combined // second) * (denominator // second), coefficient * first * second / denominator


def graded_columns(path, scales, pivot_ids):
    pivots = {pivot: i for i, pivot in enumerate(pivot_ids)}
    left, right = [], {}
    for pivot, high, rhs in triangle_from_file(path):
        i = pivots[pivot]
        assert high[pivot] == exact.E.ONE and all(key >= pivot for key in high)
        for target, value in high.items():
            j = pivots.get(target)
            d, q = next(iter(value.items()))
            radical, rational = use_radical_units(d, q, scales[target], scales[pivot])
            assert radical == 1
            if j is not None:
                if i != j:
                    left.append((i, j, rational))
            else:
                right.setdefault((0, target, scales[target]), []).append((i, -rational))
        for target, terms in rhs.items():
            for d, q in terms.items():
                radical, rational = use_radical_units(d, q, 1, scales[pivot])
                right.setdefault((1, target, radical), []).append((i, -rational))
    return left, right


def rational_image(prime, rank, left, right, cache):
    @lru_cache(maxsize=65536)
    def residue(q):
        return int(q.numerator) * pow(int(q.denominator), -1, prime) % prime

    if prime in cache:
        blocks = cache[prime]
        cache.move_to_end(prime)
    else:
        row, column, values = zip(*((i, j, residue(q)) for i, j, q in left)) if left else ((), (), ())
        matrix = csc_matrix((np.asarray(values, dtype=np.int64), (row, column)),
                            shape=(rank, rank))
        blocks = []
        for stop in range(rank, 0, -64):
            begin = max(0, stop - 64)
            slice_columns = matrix[:, begin:stop]
            blocks.append((begin, stop, slice_columns[begin:stop].toarray(),
                           slice_columns[:begin].tocsr()))
        cache[prime] = blocks
        if len(cache) > 32:
            cache.popitem(last=False)
    target = np.zeros((rank, len(right)), dtype=np.int64)
    for j, column in enumerate(right):
        for i, q in column:
            target[i, j] = residue(q)
    for begin, stop, diagonal, above in blocks:
        for row in range(stop - 1, begin - 1, -1):
            target[begin:row] = (
                target[begin:row] - diagonal[:row - begin, row - begin, None] * target[row]
            ) % prime
        # At most 64 products of residues below 2**28, so int64 cannot overflow.
        target[:begin] = (target[:begin] - above @ target[begin:stop]) % prime
    return target


def reconstruct_images(images, report, max_primes=24):
    primes = []
    residues = {}
    modulus = 1
    for p, image in images:
        # The tested prime is outside the CRT modulus.
        held_out = {tuple(k): int(image[tuple(k)]) for k in np.argwhere(image)}
        candidate = {}
        if len(primes) >= 2:
            for key in residues.keys() | held_out.keys():
                rational = ratrec(residues.get(key, 0), modulus)
                if (rational is None
                    or (rational.numerator - rational.denominator * held_out.get(key, 0)) % p):
                    break
                if rational:
                    candidate[key] = rational
            else:
                return candidate, primes, p

        inverse = pow(modulus % p, -1, p)
        for key in residues.keys() | held_out.keys():
            previous = residues.get(key, 0)
            residues[key] = previous + modulus * ((held_out.get(key, 0) - previous) * inverse % p)
        modulus *= p
        primes.append(p)
        report('prime-reconstructed', Primes=primes, NonzeroResidues=len(residues))
        if len(primes) >= max_primes:
            break
    raise ArithmeticError('rational reconstruction did not pass the held-out prime')


def verify_graded_columns(rank, left, right, reconstruction):
    for j, expected in enumerate(right):
        column = [reconstruction.get((i, j), 0) for i in range(rank)]
        replay = column.copy()
        for a, b, q in left:
            if column[b]:
                replay[a] += q * column[b]
        for a, q in expected:
            replay[a] -= q
        assert not any(replay), ('graded triangular solve exact replay failed', j)


def graded_batch(rank, left, right, report, cache):
    def images():
        for p in rational_primes():
            try:
                yield p, rational_image(p, rank, left, right, cache)
            except ValueError as exc:
                if 'invertible' not in str(exc):
                    raise

    coefficients, primes, checked = reconstruct_images(images(), report, max_primes=96)
    coefficients = {key: exact.E.Q(q.numerator, q.denominator) for key, q in coefficients.items()}
    verify_graded_columns(rank, left, right, coefficients)
    return coefficients, dict(ReconstructionPrimes=primes, HeldOutPrime=checked)


def atomic_json(path, document):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(document, sort_keys=True))
    temporary.replace(path)


def write_graded_batch(result_folder, pivots, scales, left, right, selected, report, cache):
    result_folder.mkdir(parents=True, exist_ok=True)
    coefficients, facts = graded_batch(len(pivots), left, [right[key] for key in selected],
                                       report, cache)
    output = result_folder / 'rational-columns.jsonl.gz'
    with gzip.open(output.with_suffix('.tmp'), 'wt', compresslevel=1) as stream:
        for (i, j), coefficient in sorted(coefficients.items()):
            space, key, radicand = selected[j]
            d, q = use_radical_units(1, coefficient, scales[pivots[i]], radicand) if space == 0 else (
                use_radical_units(radicand, coefficient, scales[pivots[i]], 1)
            )
            stream.write(json.dumps([pivots[i], space, key, d, str(q.numerator), str(q.denominator)]) + '\n')
    output.with_suffix('.tmp').replace(output)
    return dict(OutputSHA256=exact.hashfile(output), NonzeroCoefficients=len(coefficients), **facts)


def publish_verified_batch(batch, destination):
    receiving_path = destination / batch.name
    try:
        receiving_path.symlink_to(batch.resolve(), target_is_directory=True)
    except FileExistsError:
        return False
    return True


def run_graded(path, result_folder, report, count, offset, batch_size, audit_inputs=None,
               publication=None):
    start = time.monotonic()
    result_folder.mkdir(parents=True, exist_ok=True)
    input_digest = exact.hashfile(path)
    scales, pivots = decompose_triangle(triangle_from_file(path))
    left, right = graded_columns(path, scales, pivots)
    keys = sorted(right, key=lambda key: (-len(right[key]), key))
    assert count >= 0 and offset >= 0 and batch_size > 0
    assert offset < len(keys), 'no remaining target columns in requested interval'
    stop = min(len(keys), offset + count) if count else len(keys)
    if publication:
        assert publication.is_dir() and publication.resolve() != result_folder.resolve()
        assert offset % batch_size == 0 and (stop == len(keys) or stop % batch_size == 0)
    report('graded-columns-ready', Pivots=len(pivots), Targets=len(keys),
           PivotCoefficientTerms=len(left), Start=offset, Stop=stop,
           HeaviestRHSCount=len(right[keys[offset]]))

    cache = OrderedDict()
    chunks = []
    for batch_start in range(offset, stop, batch_size):
        selected = keys[batch_start:min(stop, batch_start + batch_size)]
        batch = result_folder / ('batch-%06d' % batch_start)
        marker = batch / 'result.json'
        required = dict(InputSHA256=input_digest, Offset=batch_start, Columns=len(selected))
        if marker.exists():
            result = json.loads(marker.read_text())
            assert all(result[k] == v for k, v in required.items())
            assert result['Passed'] and result['ExactTriangularRowsReplayed']
            assert result['OutputSHA256'] == exact.hashfile(batch / 'rational-columns.jsonl.gz')
        else:
            report('solving-modular-target-batch', **required)
            facts = write_graded_batch(batch, pivots, scales, left, right, selected, report, cache)
            result = dict(Passed=True, ExactTriangularRowsReplayed=True, **required, **facts)
            atomic_json(marker, result)
        chunks.append(result)
        if publication and publish_verified_batch(batch, publication):
            report('verified-batch-published', Offset=batch_start, Columns=len(selected))
        report('modular-target-batch-verified', Offset=batch_start,
               ColumnsDone=batch_start + len(selected) - offset, Requested=stop - offset,
               Coefficients=result['NonzeroCoefficients'])

    result = dict(Passed=True, InputSHA256=input_digest, Columns=stop - offset,
                  TotalColumns=len(keys), Offset=offset, Pivots=len(pivots),
                  ExactTriangularRowsReplayed=True, OriginalRowsAuditPending=True,
                  Seconds=time.monotonic() - start, Batches=chunks)
    atomic_json(result_folder / 'result.json', result)
    if audit_inputs:
        assert offset == 0 and stop == len(keys)
        audit = audit_forward_rows(path, *audit_inputs, report)
        result.update(audit, OriginalRowsAuditPending=False)
        atomic_json(result_folder / 'result.json', result)
    return result


def audit_forward_rows(basis_path, source, residual_path, report):
    # The checked triangular substitution composes with this exact forward
    # replay to certify every source equation, including the non-pivot rows.
    report('replaying-original-forward-certificate')
    pivots = []
    with basis_path.open() as stream:
        for line in stream:
            row = json.loads(line)
            pivots.append([row['Trace']['SourceRow'], row['Pivot']])
    pivots.sort()
    rows = 0
    nonlinear = 0
    with residual_path.open() as stream:
        def verify_residual(ordinal, residual, source_row):
            nonlocal rows, nonlinear
            item = json.loads(next(stream))
            assert item['SourceRow'] == ordinal and item['TaskID'] == source_row['TaskID']
            assert item['OriginalOrdinal'] == source_row['OriginalOrdinal']
            assert item['Component'] == source_row['Component']
            assert exact.decode_rhs(item['PolynomialRHS']) == residual
            rows += 1
            nonlinear += any(len(key[1]) > 1 for key in residual)

        basis, traces = exact.forward(exact.read_rows(source), {'Pivots': pivots},
                                      verify_residual, report)
        assert not stream.read()
    with basis_path.open() as stream:
        for pivot in sorted(basis):
            saved = json.loads(next(stream))
            assert saved['Pivot'] == pivot and traces[pivot] == saved['Trace']
            high, rhs = basis[pivot]
            assert high == {j: exact.E.decode(a) for j, a in saved['HighTerms']}
            assert rhs == exact.decode_rhs(saved['PolynomialRHS'])
        assert not stream.read()
    return dict(OriginalPolynomialRowsReplayedExactly=True, Rows=rows,
                RowsWithNonlinearProducts=nonlinear, OriginalRowsSHA256=exact.hashfile(source),
                ResidualsSHA256=exact.hashfile(residual_path), ExactComposedReplay=True)


def coordinate_matrices(basis):
    pivots = sorted(basis)
    locations = {key: i for i, key in enumerate(pivots)}
    targets = sorted(
        {(0, key) for high, _ in basis.values() for key in high if key not in locations}
        | {(1, key) for _, rhs in basis.values() for key in rhs}
    )
    columns = {key: j for j, key in enumerate(targets)}
    upper, right = [], []
    for row, pivot in enumerate(pivots):
        high, rhs = basis[pivot]
        assert high[pivot] == exact.E.ONE and all(key >= pivot for key in high)
        upper.extend((row, locations[key], coeff) for key, coeff in high.items() if key in locations)
        right.extend((row, columns[0, key], {d: -q for d, q in coeff.items()})
                     for key, coeff in high.items() if key not in locations)
        right.extend((row, columns[1, key], {d: -q for d, q in coeff.items()})
                     for key, coeff in rhs.items())
    return pivots, targets, upper, right


def prime_images(p, field, shape, upper, right):
    roots = field.roots(p)
    degree = len(roots)
    r, n = shape
    images = np.empty((degree, r, n), dtype=np.int32)
    for sign in range(degree):
        @lru_cache(maxsize=65536)
        def value(coefficient):
            return sum(
                (-1 if (sign & field.coordinates[d][0]).bit_count() % 2 else 1)
                * int(q.numerator) * pow(int(q.denominator), -1, p) * roots[d]
                for d, q in coefficient
            ) % p

        left = np.zeros((r, r), dtype=np.int64)
        rhs = np.zeros((r, n), dtype=np.int64)
        for i, j, a in upper:
            left[i, j] = value(tuple(a.items()))
        for i, j, a in right:
            rhs[i, j] = value(tuple(a.items()))
        images[sign] = solve_unit_upper(left, rhs, p)

    stride = 1
    while stride < degree:
        for start in range(0, degree, 2 * stride):
            first, second = images[start:start + stride], images[start + stride:start + 2 * stride]
            saved = first.copy()
            first[:] = (saved + second) % p
            second[:] = (saved - second) % p
        stride *= 2
    for d, (index, _) in field.coordinates.items():
        inverse = pow(degree * roots[d] % p, -1, p)
        images[index] = images[index].astype(np.int64) * inverse % p
    return images


def reconstruct(pivots, targets, upper, right, report):
    shape = len(pivots), len(targets)
    field = RadicalField({d for rows in (upper, right) for _, _, a in rows for d in a},
                         math.prod(shape))
    report('field-determined', Degree=len(field.coordinates), Pivots=shape[0], Targets=shape[1])
    def images():
        for p in finite_primes(field.basis):
            try:
                yield p, prime_images(p, field, shape, upper, right)
            except ValueError as exc:
                if 'invertible' not in str(exc):
                    raise

    candidate, primes, checked = reconstruct_images(images(), report)
    return candidate, field, primes, checked


def produce_map(basis, report):
    pivots, targets, upper, right = coordinate_matrices(basis)
    coefficients, field, primes, checked = reconstruct(pivots, targets, upper, right, report)
    radical = {index: d for d, (index, _) in field.coordinates.items()}
    mapping = {pivot: ({}, {}) for pivot in pivots}
    for (part, row, col), value in coefficients.items():
        space, target = targets[col]
        term = mapping[pivots[row]][space].setdefault(target, {})
        term[radical[part]] = exact.E.Q(value.numerator, value.denominator)
    return mapping, dict(ReconstructionPrimes=primes, HeldOutPrime=checked,
                         RadicalFieldBaseline=field.basis, NonzeroCoefficients=len(coefficients))


def select_pivots(source, report):
    generators = sorted({
        g for _, high, _ in exact.read_rows(source)
        for coefficient in high.values() for d in coefficient for g in exact.E.factor(d)
    })
    selected = []
    for prime, roots in exact.E.embeddings(generators):
        report('modular-pivot-selection', Prime=prime)
        selected.append(exact.project(exact.read_rows(source), prime, roots))
    assert all(item['Pivots'] == selected[0]['Pivots'] for item in selected)
    return selected


def write_triangle(source, result_folder, report):
    start = time.monotonic()
    result_folder.mkdir(parents=True, exist_ok=True)
    basis_path = result_folder / 'basis.jsonl'
    residual_path = result_folder / 'residuals.jsonl'
    result_path = result_folder / 'triangle.json'
    input_digest = exact.hashfile(source)
    if result_path.exists():
        result = json.loads(result_path.read_text())
        assert result['Passed'] and result['InputSHA256'] == input_digest
        assert result['BasisSHA256'] == exact.hashfile(basis_path)
        assert result['ResidualsSHA256'] == exact.hashfile(residual_path)
        return result

    selected = select_pivots(source, report)
    rows = 0
    with residual_path.with_suffix('.tmp').open('w') as stream:
        def emit(ordinal, residual, meta):
            nonlocal rows
            rows += 1
            line = {k: meta.get(k) for k in ('TaskID', 'OriginalOrdinal', 'Component')}
            line.update(SourceRow=ordinal, PolynomialRHS=exact.encode_rhs(residual))
            stream.write(json.dumps(line, separators=(',', ':')) + '\n')

        basis, traces = exact.forward(exact.read_rows(source), selected[0], emit, report)
    residual_path.with_suffix('.tmp').replace(residual_path)
    with basis_path.with_suffix('.tmp').open('w') as stream:
        for pivot, (high, rhs) in sorted(basis.items()):
            line = dict(Pivot=pivot, HighTerms=[[j, exact.E.encode(a)] for j, a in sorted(high.items())],
                        PolynomialRHS=exact.encode_rhs(rhs), Trace=traces[pivot])
            stream.write(json.dumps(line, separators=(',', ':')) + '\n')
    basis_path.with_suffix('.tmp').replace(basis_path)
    result = dict(Passed=True, Rows=rows, Pivots=len(basis), InputSHA256=input_digest,
                  BasisSHA256=exact.hashfile(basis_path), ResidualsSHA256=exact.hashfile(residual_path),
                  PivotPrimes=[item['Prime'] for item in selected], Seconds=time.monotonic() - start)
    atomic_json(result_path, result)
    return result


def run(source, result_folder, report):
    start = time.monotonic()
    result_folder.mkdir(parents=True, exist_ok=True)
    selected = select_pivots(source, report)
    residuals = []
    basis, trace = exact.forward(
        exact.read_rows(source), selected[0],
        lambda ordinal, poly, meta: residuals.append(poly), report,
    )
    del trace
    mapping, facts = produce_map(basis, report)
    nonlinear = 0
    for i, (_, high, rhs) in enumerate(exact.read_rows(source)):
        remaining, reconstructed = exact.substitute(high, rhs, mapping)
        assert not remaining and reconstructed == residuals[i], ('exact original row replay failed', i)
        nonlinear += any(len(key[1]) > 1 for key in reconstructed)
    map_path = result_folder / 'map.jsonl'
    residual_path = result_folder / 'residuals.jsonl'
    with map_path.with_suffix('.tmp').open('w') as stream:
        for pivot, (high, rhs) in sorted(mapping.items()):
            line = dict(OriginalHighCoordinate=pivot, HighTerms=[[j, exact.E.encode(a)]
                        for j, a in sorted(high.items())], PolynomialRHS=exact.encode_rhs(rhs))
            stream.write(json.dumps(line, separators=(',', ':')) + '\n')
    map_path.with_suffix('.tmp').replace(map_path)
    with residual_path.with_suffix('.tmp').open('w') as stream:
        for ordinal, ((meta, _, _), residual) in enumerate(zip(exact.read_rows(source), residuals), 1):
            line = {k: meta.get(k) for k in ('TaskID', 'OriginalOrdinal', 'Component')}
            line.update(SourceRow=ordinal, PolynomialRHS=exact.encode_rhs(residual))
            stream.write(json.dumps(line, separators=(',', ':')) + '\n')
    residual_path.with_suffix('.tmp').replace(residual_path)

    result = dict(Passed=True, InputSHA256=exact.hashfile(source), Rows=len(residuals),
                  HighRank=len(mapping), OriginalPolynomialRowsReplayedExactly=True,
                  NonlinearResidualRows=nonlinear, EqualityScaling=False,
                  MapSHA256=exact.hashfile(map_path), ResidualsSHA256=exact.hashfile(residual_path),
                  Seconds=time.monotonic() - start, **facts)
    atomic_json(result_folder / 'result.json', result)
    return result


def run_selected(source, result_folder, selected, report):
    """Public-style one-pass reduction from a sealed finite-field pivot certificate.

    The pivot scan and exact reduction are kept in one logical worker. The
    worker writes only the affine map and polynomial residuals required by the
    next stage, while replaying every original row before publishing them.
    """
    start = time.monotonic()
    result_folder.mkdir(parents=True, exist_ok=True)
    assert selected and all(item.get('Pivots') == selected[0].get('Pivots') for item in selected)
    residuals = []
    basis, trace = exact.forward(
        exact.read_rows(source), selected[0],
        lambda ordinal, poly, meta: residuals.append(poly), report,
    )
    del trace
    mapping, facts = produce_map(basis, report)
    nonlinear = 0
    for i, (_, high, rhs) in enumerate(exact.read_rows(source)):
        remaining, reconstructed = exact.substitute(high, rhs, mapping)
        assert not remaining and reconstructed == residuals[i], ('exact original row replay failed', i)
        nonlinear += any(len(key[1]) > 1 for key in reconstructed)
    map_path = result_folder / 'map.jsonl'
    residual_path = result_folder / 'residuals.jsonl'
    with map_path.with_suffix('.tmp').open('w') as stream:
        for pivot, (high, rhs) in sorted(mapping.items()):
            line = dict(OriginalHighCoordinate=pivot,
                        HighTerms=[[j, exact.E.encode(a)] for j, a in sorted(high.items())],
                        PolynomialRHS=exact.encode_rhs(rhs))
            stream.write(json.dumps(line, separators=(',', ':')) + '\n')
    map_path.with_suffix('.tmp').replace(map_path)
    with residual_path.with_suffix('.tmp').open('w') as stream:
        for ordinal, ((meta, _, _), residual) in enumerate(zip(exact.read_rows(source), residuals), 1):
            line = {k: meta.get(k) for k in ('TaskID', 'OriginalOrdinal', 'Component')}
            line.update(SourceRow=ordinal, PolynomialRHS=exact.encode_rhs(residual))
            stream.write(json.dumps(line, separators=(',', ':')) + '\n')
    residual_path.with_suffix('.tmp').replace(residual_path)
    result = dict(Passed=True, InputSHA256=exact.hashfile(source), Rows=len(residuals),
                  HighRank=len(mapping), OriginalPolynomialRowsReplayedExactly=True,
                  NonlinearResidualRows=nonlinear, EqualityScaling=False,
                  MapSHA256=exact.hashfile(map_path), ResidualsSHA256=exact.hashfile(residual_path),
                  PivotPrimes=[item.get('Prime') for item in selected],
                  Seconds=time.monotonic() - start, **facts)
    atomic_json(result_folder / 'result.json', result)
    return result


if __name__ == '__main__':
    try:
        import gmpy2
    except ImportError:
        pass
    else:
        exact.E.Q = gmpy2.mpq
        exact.E.ONE = {1: gmpy2.mpq(1)}

    parser = argparse.ArgumentParser()
    parser.add_argument('source', type=Path)
    parser.add_argument('result_folder', type=Path)
    parser.add_argument('--graded-count', type=int)
    parser.add_argument('--graded-offset', type=int, default=0)
    parser.add_argument('--batch-size', type=int, default=32)
    parser.add_argument('--audit-original', nargs=2, type=Path)
    parser.add_argument('--publish-verified-to', type=Path)
    parser.add_argument('--write-triangle', action='store_true')
    args = parser.parse_args()

    def progress(stage, **facts):
        print(json.dumps(dict(Stage=stage, **facts)), flush=True)

    if args.write_triangle:
        result = write_triangle(args.source, args.result_folder, progress)
    elif args.graded_count is None:
        result = run(args.source, args.result_folder, progress)
    else:
        result = run_graded(args.source, args.result_folder, progress, args.graded_count,
                            args.graded_offset, args.batch_size, args.audit_original,
                            args.publish_verified_to)
    print(json.dumps(result), flush=True)
