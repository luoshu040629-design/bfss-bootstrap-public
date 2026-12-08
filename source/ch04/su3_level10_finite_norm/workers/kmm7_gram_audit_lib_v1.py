"""Interval LDL and explicit negative Rayleigh witnesses for frozen native states."""
import struct
from flint import arb, fmpq
from functools import lru_cache


@lru_cache(maxsize=131072)
def coefficient(a, b):
    return arb(fmpq(a)) + arb(2).sqrt() * arb(fmpq(b))


def matrix(raw, offset=0, decode=True):
    h, w = struct.unpack_from('<qq', raw, offset)
    assert 0 <= h <= 5338 and 0 <= w <= 5338
    offset += 16
    assert offset + 92 * h * w <= len(raw)
    values = []
    if decode:
        for i in range(h * w):
            at = offset + 92 * i
            size, exponent = struct.unpack_from('<iq', raw, at)
            count = abs(size)
            assert count <= 10
            mantissa = int.from_bytes(raw[at+12:at+12+8*count], 'little')
            assert not size or mantissa >> (64 * (count - 1))
            value = arb(mantissa) * arb(2)**(64 * (exponent - count)) if size else arb(0)
            values.append(-value if size < 0 else value)
    return (h, w, values), offset + 92 * h * w


def ldl(a):
    n = len(a)
    lower = [[arb(0) for _ in range(n)] for _ in range(n)]
    diagonal = []
    for j in range(n):
        pivot = a[j][j] - sum((diagonal[k]*lower[j][k]*lower[j][k] for k in range(j)), arb(0))
        assert pivot.is_finite()
        if not pivot > 0:
            result = dict(StrictPositiveDefinite=False, NegativePivotCertified=bool(pivot < 0),
                          PivotZeroBased=j, PivotEnclosure=pivot.str(90), NegativeRayleighCertified=False)
            if pivot < 0:
                v = [arb(0) for _ in range(n)]
                v[j] = arb(1)
                for i in range(j-1, -1, -1):
                    v[i] = -sum((lower[k][i]*v[k] for k in range(i+1, j+1)), arb(0))
                norm = sum((x*x for x in v), arb(0))
                value = sum((v[i]*a[i][k]*v[k] for i in range(j+1) for k in range(j+1)), arb(0))
                result.update(NegativeRayleighCertified=bool(value < 0),
                              QuadraticFormEnclosure=value.str(90),
                              NormalizedRayleighEnclosure=(value/norm).str(90),
                              Witness=[x.str(180) for x in v])
            return result
        diagonal.append(pivot)
        lower[j][j] = arb(1)
        for i in range(j+1, n):
            lower[i][j] = (a[i][j] - sum((lower[i][k]*diagonal[k]*lower[j][k] for k in range(j)), arb(0))) / pivot
    return dict(StrictPositiveDefinite=True, NegativePivotCertified=False,
                NegativeRayleighCertified=False, PivotZeroBased=None)


def self_test():
    assert ldl([[arb(2), arb(1)], [arb(1), arb(2)]])['StrictPositiveDefinite']
    assert ldl([[arb(1), arb(2)], [arb(2), arb(1)]])['NegativeRayleighCertified']
    assert not ldl([[arb(0)]])['NegativeRayleighCertified']
    return True
