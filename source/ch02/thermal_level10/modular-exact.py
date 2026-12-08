"""Sparse finite-field projections followed by exact multiquadratic elimination.

Input coefficients are exact sums q*sqrt(d), never decimal approximations.
This adapter uses the existing large-N equations, with no finite-N identities.
"""
import argparse
import hashlib
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path


def decode(v):
    out = {}
    for d, a, b in v:
        out[int(d)] = out.get(int(d), Q(0)) + Q(int(a), int(b))
    return {d: q for d, q in out.items() if q}


def encode(v):
    return [[d, str(q.numerator), str(q.denominator)] for d, q in sorted(v.items()) if q]


ONE = {1: Q(1)}


def add(a, b, sign=1):
    out = dict(a)
    for d, q in b.items():
        x = out.get(d, Q(0)) + sign * q
        if x:
            out[d] = x
        else:
            out.pop(d, None)
    return out


def mul(a, b):
    out = {}
    for d, q in a.items():
        for e, r in b.items():
            g = math.gcd(d, e)
            k = d // g * (e // g)
            out[k] = out.get(k, Q(0)) + q * r * g
    return {d: q for d, q in out.items() if q}


@lru_cache(maxsize=32768)
def factor(n):
    out = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out.append(n)
    return tuple(out)


def inv(a):
    if not a:
        raise ZeroDivisionError('exact zero field element')
    if len(a) == 1:
        d, q = next(iter(a.items()))
        return {d: 1 / (q * d)}
    p = factor(next(d for d in a if d != 1))[0]
    conjugate = {d: (-q if d % p == 0 else q) for d, q in a.items()}
    norm = mul(a, conjugate)
    assert all(d % p for d in norm), 'quadratic norm did not reduce the field'
    result = mul(conjugate, inv(norm))
    assert mul(a, result) == ONE
    return result


def prime(n):
    if n < 2:
        return False
    return all(n % p for p in range(2, int(math.sqrt(n)) + 1))


def sqrt_mod(a, p):
    a %= p
    if not a:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        raise ValueError('nonsquare embedding')
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    c, x, t, m = pow(z, q, p), pow(a, (q + 1) // 2, p), pow(a, q, p), s
    while t != 1:
        i, u = 1, t * t % p
        while u != 1:
            u = u * u % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        x, t, c, m = x * b % p, t * b * b % p, b * b % p, i
    return min(x, p - x)


def embeddings(generators, count=3):
    out = []
    for p in range(1048573, 100000, -2):
        if p % 8 != 1 or not prime(p):
            continue
        if any(g % p == 0 or pow(g, (p - 1) // 2, p) != 1 for g in generators):
            continue
        roots = {g: sqrt_mod(g, p) for g in generators}
        out.append((p, roots))
        if len(out) == count:
            return out
    raise RuntimeError('not enough compatible primes')


@lru_cache(maxsize=65536)
def inverse_mod(denominator, p):
    if denominator % p == 0:
        raise ValueError('prime divides exact denominator')
    return pow(denominator % p, p - 2, p)


def residue(a, p, roots):
    total = 0
    for d, q in a.items():
        if q.denominator % p == 0:
            raise ValueError('prime divides exact denominator')
        root = 1
        for g in factor(d):
            root = root * roots[g] % p
        total += q.numerator * inverse_mod(q.denominator, p) * root
    return total % p


def rows_from(path):
    with Path(path).open() as stream:
        for line in stream:
            doc = json.loads(line)
            row = {j: decode(v) for j, v in zip(doc['Indices'], doc['Coefficients']) if v}
            constant = decode(doc['Constant'])
            if constant:
                row[0] = constant
            yield row


def modular_basis(path, p, roots, report=None):
    basis, pivots = {}, []
    count = 0
    for ordinal, row in enumerate(rows_from(path), 1):
        v = {j: residue(a, p, roots) for j, a in row.items()}
        v = {j: a for j, a in v.items() if a}
        while any(v):
            c = min(j for j in v if j)
            if c not in basis:
                scale = pow(v[c], p - 2, p)
                basis[c] = {j: a * scale % p for j, a in v.items()}
                pivots.append([ordinal, c])
                break
            coefficient = v[c]
            for j, a in basis[c].items():
                value = (v.get(j, 0) - coefficient * a) % p
                if value:
                    v[j] = value
                else:
                    v.pop(j, None)
        if v and set(v) == {0}:
            raise RuntimeError('nonzero constant equality modulo {}'.format(p))
        count = ordinal
        if report and ordinal % 128 == 0:
            report('modular-projection', Rows=ordinal, Rank=len(basis), Prime=p)
    return dict(Prime=p, Roots=roots, Rank=len(basis), Pivots=pivots, Rows=count)


def exact_basis(path, selected, report=None):
    basis, traces, pivots = {}, {}, []
    wanted = dict(selected['Pivots'])
    # Replaying every original row gives an exact dependency certificate, including rows
    # that were discarded by modular projection. A hidden dependence cannot pass this gate.
    for ordinal, original in enumerate(rows_from(path), 1):
        v, trace = dict(original), []
        while any(v):
            c = min(j for j in v if j)
            if c not in basis:
                if wanted.get(ordinal) != c:
                    raise RuntimeError('modular/exact pivot mismatch at row {}'.format(ordinal))
                denominator = v[c]
                inverse = inv(denominator)
                basis[c] = {j: mul(a, inverse) for j, a in v.items()}
                traces[c] = dict(SourceRow=ordinal, Subtractions=trace, Normalization=encode(denominator))
                pivots.append([ordinal, c])
                break
            coefficient = v[c]
            trace.append([c, encode(coefficient)])
            for j, a in basis[c].items():
                value = add(v.get(j, {}), mul(coefficient, a), -1)
                if value:
                    v[j] = value
                else:
                    v.pop(j, None)
        if v and set(v) == {0}:
            raise RuntimeError('exact inconsistent constant equality at row {}'.format(ordinal))
        if report and ordinal % 128 == 0:
            report('exact-elimination', Rows=ordinal, Rank=len(basis))
    assert pivots == selected['Pivots'], 'unreplayed modular pivot'
    return basis, traces


def substitute(row, coordinate_map):
    out = {0: row[0]} if row.get(0) else {}
    for j, coefficient in row.items():
        if j == 0:
            continue
        for k, a in coordinate_map.get(j, {j: ONE}).items():
            value = add(out.get(k, {}), mul(coefficient, a))
            if value:
                out[k] = value
            else:
                out.pop(k, None)
    return out


def back_substitute(basis):
    mapping = {}
    for c in sorted(basis, reverse=True):
        rhs = {j: {d: -q for d, q in a.items()} for j, a in basis[c].items() if j != c}
        mapping[c] = substitute(rhs, mapping)
    return mapping


def projection_worker(path, p, roots, output):
    def report(stage, **values):
        target = Path(str(output) + '.prime-{}.status.json'.format(p))
        temporary = target.with_suffix('.tmp')
        temporary.write_text(json.dumps(dict(Stage=stage, Time=time.time(), **values)))
        temporary.replace(target)
    return modular_basis(path, p, roots, report)


def compile_exact(path, out, report=None, projection_workers=1):
    start = time.time()
    generators = sorted({g for row in rows_from(path) for a in row.values() for d in a for g in factor(d)})
    primes = embeddings(generators)
    if projection_workers > 1:
        with ProcessPoolExecutor(max_workers=min(3, projection_workers)) as executor:
            futures = [executor.submit(projection_worker, path, p, roots, out) for p, roots in primes]
            projections = [future.result() for future in futures]
    else:
        projections = [modular_basis(path, p, roots, report) for p, roots in primes]
    if any(p['Pivots'] != projections[0]['Pivots'] for p in projections[1:]):
        raise RuntimeError('independent-prime rank/pivot mismatch; retry primes before exact elimination')
    basis, traces = exact_basis(path, projections[0], report)
    mapping = back_substitute(basis)
    checked = 0
    for row in rows_from(path):
        assert not substitute(row, mapping), 'exact original equation substitution failed'
        checked += 1
        if report and checked % 128 == 0:
            report('exact-original-equation-verification', Rows=checked, Rank=len(basis))
    def digest(filename):
        h = hashlib.sha256()
        with Path(filename).open('rb') as stream:
            for chunk in iter(lambda: stream.read(1048576), b''):
                h.update(chunk)
        return h.hexdigest()
    basis_path = Path(out).with_suffix('.basis.jsonl')
    map_path = Path(out).with_suffix('.map.jsonl')
    with basis_path.open('w') as stream:
        for c in basis:
            stream.write(json.dumps(dict(Pivot=c, Terms=[[j, encode(a)] for j, a in sorted(basis[c].items())], Trace=traces[c]), separators=(',', ':')) + '\n')
    with map_path.open('w') as stream:
        for c in mapping:
            stream.write(json.dumps(dict(OriginalCoordinate=c, Terms=[[j, encode(a)] for j, a in sorted(mapping[c].items())]), separators=(',', ':')) + '\n')
    result = dict(Schema='BFSSExactReductionComponent-v2', Passed=True, InputSHA256=digest(path),
                  Rows=checked, Rank=len(basis), Generators=generators, Projections=projections,
                  BasisAndEliminationDAGPath=str(basis_path), BasisAndEliminationDAGSHA256=digest(basis_path),
                  OriginalCoordinateMapPath=str(map_path), OriginalCoordinateMapSHA256=digest(map_path),
                  ExactOriginalEquationsVerified=True, DecimalInputUsed=False, Seconds=time.time() - start)
    Path(out).write_text(json.dumps(result, separators=(',', ':')))
    return {k: v for k, v in result.items() if k != 'Projections'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('input')
    parser.add_argument('output')
    parser.add_argument('--projection-workers', type=int, default=1)
    args = parser.parse_args()
    def status(stage, **kw):
        doc = dict(Stage=stage, Time=time.time(), **kw)
        target = Path(args.output + '.status.json')
        temp = target.with_suffix('.tmp')
        temp.write_text(json.dumps(doc)); temp.replace(target)
    print(json.dumps(compile_exact(args.input, args.output, status, args.projection_workers)), flush=True)
