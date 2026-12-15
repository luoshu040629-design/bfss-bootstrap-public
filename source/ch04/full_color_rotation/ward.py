"""Exact output-truncated Ward polynomials over Q(i,sqrt(2)).

This generates algebraic candidates, not an operator-domain certificate.
No scalar moment missing from an external coordinate chart is set to zero.
"""
from fractions import Fraction as Fr
from . import basis as B, pairing as Pa, physical_model as P


def weight(monomial):
    return sum(a*len(seq) for a, seq in zip((2, 4, 3), monomial))


def parity(poly):
    values = {len(m[2]) % 2 for m, z in poly.items() if any(z)}
    if len(values) > 1:
        raise ValueError('Ward inputs must have homogeneous fermion parity')
    return next(iter(values)) if values else None


def dagger(poly):
    """Physical adjunction in the same component basis, over Q(i,sqrt(2))."""
    return P.join_parts(tuple(Pa.dagger(part) for part in P.parts(poly)))


def product(left, right, *, hbar=Fr(1, 3), bracket=False):
    """Use all channels for a product, only twice the odd ones for a bracket.

    Splitting Q(sqrt(2)) into its two rational components reuses the same
    canonical Moyal-Clifford kernel as the Gram construction. Pairing tables
    are not changed globally. Three-contraction quantum terms are retained.
    """
    if bracket:
        parity(left)
        parity(right)
    out = {}
    for r, a in enumerate(P.parts(left)):
        for s, b in enumerate(P.parts(right)):
            if not a or not b:
                continue
            terms = (Pa.graded_commutator(a, b, hbar=hbar) if bracket
                     else Pa.star(a, b, hbar=hbar))
            factor = 2 if r+s == 2 else 1
            for mon, (re, im) in terms.items():
                value = list(P.ZERO)
                value[(r+s) % 2] = factor*re
                value[(r+s) % 2+2] = factor*im
                P.addto(out, mon, tuple(value))
    return P.clean(out)


def contracted_ward(components, *, operation, cutoff=20, hbar=Fr(1, 3)):
    """Sum (coefficient, generator, multiplier) in a scalar invariant channel.

    Cutoff is checked on the combined exact result, never on A*G first.
    Exceeding it raises instead of silently discarding higher moments.
    Callers supply the invariant contraction and must separately establish
    finite expectation forms and vanishing boundary terms.
    """
    if operation not in ('product', 'graded_commutator'):
        raise ValueError('Unknown Ward operation')
    out = {}
    for coefficient, generator, multiplier in components:
        if operation == 'product':
            # Preserve the historical right-annihilator ordering A star G.
            value = product(multiplier, generator, hbar=hbar)
        else:
            value = product(generator, multiplier, hbar=hbar, bracket=True)
        # Q4 multiplication, avoiding any conversion through floats.
        for mon, c in value.items():
            ar, ai = coefficient[:2], coefficient[2:]
            br, bi = c[:2], c[2:]
            def mul(a, b):
                return (a[0]*b[0]+2*a[1]*b[1], a[0]*b[1]+a[1]*b[0])
            rr, ii, ri, ir = mul(ar, br), mul(ai, bi), mul(ar, bi), mul(ai, br)
            P.addto(out, mon, (rr[0]-ii[0], rr[1]-ii[1], ri[0]+ir[0], ri[1]+ir[1]))
    out = P.clean(out)
    if any(weight(m) > cutoff for m in out):
        raise ValueError('Ward result exceeds the moment cutoff; no terms were discarded')
    return out


def is_scalar_invariant(poly):
    return (all(B.weight_of(m) == (0,)*6 for m in poly) and
            all(not P.derive(poly, e) for e in B.action()['raise']))


def candidate_record(poly, *, source_hashes, cutoff=20):
    if any(weight(m) > cutoff for m in poly):
        raise ValueError('Moment cutoff exceeded')
    if not is_scalar_invariant(poly):
        raise ValueError('A contracted Ward expectation must be a scalar invariant')
    return dict(Schema='SU3-output-cutoff-Ward-candidate-v1',
                Polynomial=[[list(map(list, m)), list(map(str, q))] for m, q in sorted(poly.items())],
                OutputWeights=sorted({weight(m) for m in poly}),
                SourceHashes=source_hashes, ExactScalarInvariant=True,
                DomainAdmissionPending=True, MomentProjectionPending=True,
                IncludedInPhysicalSDP=False)
