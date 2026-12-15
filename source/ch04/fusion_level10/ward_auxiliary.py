"""Eliminate auxiliary moments only after combining all admitted Ward rows.

Rows must already be in a REAL Hermitian moment chart. Coefficients are
exact a+b*sqrt(2), serialized as [a,b]. Do not feed complex raw symbols here:
their Hermitian real/imaginary equations have to be constructed first.
Each returned equation includes an exact input-row combination witness.
The same elimination also handles an explicitly bounded ambient-grade
extension; it does not claim completeness beyond that ambient cutoff.
"""
import argparse
import json
from fractions import Fraction as F

ZERO = (F(0), F(0))
ONE = (F(1), F(0))


def parse(v):
    if isinstance(v, (list, tuple)):
        if len(v) != 2:
            raise ValueError('Expected real Q(sqrt(2)) coefficients, not complex symbols')
        if any(isinstance(x,float) for x in v):
            raise TypeError('An exact coefficient is required')
        return tuple(F(x) for x in v)
    if isinstance(v, float):
        raise TypeError('An exact coefficient is required')
    return (F(v), F(0))


def add(a, b):
    return (a[0]+b[0], a[1]+b[1])


def mul(a, b):
    return (a[0]*b[0]+2*a[1]*b[1], a[0]*b[1]+a[1]*b[0])


def inv(a):
    den = a[0]*a[0]-2*a[1]*a[1]
    if not den:
        raise ZeroDivisionError('Zero field pivot')
    return (a[0]/den, -a[1]/den)


def axpy(target, source, factor):
    for k, v in source.items():
        z = add(target.get(k, ZERO), mul(factor, v))
        if z == ZERO:
            target.pop(k, None)
        else:
            target[k] = z


def eliminate_auxiliaries(rows, auxiliary_columns):
    """Project a homogeneous equality system onto retained moment columns.

    No grouping by field content or generator family is performed: Q/H/etc.
    rows may cancel each other's auxiliary moments. No auxiliary is fixed
    to zero. This is purely linear elimination, not physical admission.
    """
    auxiliary = set(map(str,auxiliary_columns))
    originals = [{str(k): parse(v) for k, v in row.items() if parse(v) != ZERO}
                 for row in rows]
    pivots = {}
    results = []
    for index, original in enumerate(originals):
        row, witness = dict(original), {index:ONE}
        # New pivots need not be lexicographically monotone. Insertion order
        # is triangular: each new pivot has already eliminated older ones.
        for pivot, (basis, combination) in pivots.items():
            c = row.get(pivot, ZERO)
            if c != ZERO:
                factor = (-c[0], -c[1])
                axpy(row, basis, factor)
                axpy(witness, combination, factor)
        remaining = sorted(auxiliary.intersection(row))
        if remaining:
            pivot = remaining[0]
            scale = inv(row[pivot])
            row = {k:mul(scale,v) for k,v in row.items()}
            witness = {k:mul(scale,v) for k,v in witness.items()}
            pivots[pivot] = (row, witness)
        elif row:
            replay = {}
            for source, c in witness.items():
                axpy(replay, originals[source], c)
            if replay != row or auxiliary.intersection(replay):
                raise ArithmeticError('Auxiliary elimination replay failed')
            results.append((row, witness))
    return dict(AuxiliaryRank=len(pivots), RetainedEquations=results,
                ExactInputCombinationReplay=True, AuxiliaryVariablesSetToZero=False,
                PhysicalDomainAdmissionEstablished=False)


def connected_components(rows):
    """Column-connected components of the ACTUAL assembled sparse system."""
    parent = {}
    def find(k):
        parent.setdefault(k,k)
        if parent[k] != k:
            parent[k] = find(parent[k])
        return parent[k]
    for row in rows:
        columns = [str(k) for k,v in row.items() if parse(v) != ZERO]
        if not columns:
            continue
        leader = find(columns[0])
        for k in columns[1:]:
            parent[find(k)] = leader
    groups = {}
    for k in parent:
        groups.setdefault(find(k),[]).append(k)
    return sorted((sorted(g) for g in groups.values()),key=lambda g:g[0])


def serial(row):
    return {str(k):[str(v[0]),str(v[1])] for k,v in row.items()}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input')
    parser.add_argument('output')
    args = parser.parse_args()
    from pathlib import Path
    import hashlib
    raw = Path(args.input).read_bytes()
    data = json.loads(raw)
    if data.get('RealHermitianChart') is not True:
        raise ValueError('RealHermitianChart must be explicitly established upstream')
    result = eliminate_auxiliaries(data['Rows'],data['AuxiliaryColumns'])
    result['RetainedEquations'] = [dict(Row=serial(r),InputRowCombination=serial(w))
                                   for r,w in result['RetainedEquations']]
    result.update(InputSHA256=hashlib.sha256(raw).hexdigest(),
                  ColumnComponents=connected_components(data['Rows']),
                  IncludedInPhysicalSDP=False)
    Path(args.output).write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
