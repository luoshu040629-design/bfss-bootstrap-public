"""Exact coefficient functionals of a Ward bracket without expanding its source.

Each reverse candidate is reconstructed from all possible odd contraction
channels. The canonical Moyal-Clifford kernel evaluates its coefficient,
including repeated bosons and all fermionic signs. No coefficient sampling
or finite-field approximation enters the resulting functional.
"""
import itertools
from fractions import Fraction


def submultisets(sequence):
    return sorted({part for n in range(len(sequence)+1)
                   for part in itertools.combinations(sequence,n)})


def remove(sequence, selected):
    rest=list(sequence)
    for index in selected:
        if index not in rest:
            return None
        rest.remove(index)
    return tuple(rest)


def reverse_functional(generator, output, source_grade, ward, hbar=Fraction(1,3)):
    """Return source-monomial -> coefficient for one output coefficient.

    A source with coefficients c has bracket coefficient sum(q[m]*c[m]).
    Its homogeneous field grade is required, so unrelated contraction
    channels never become implicit zero assignments to unknown moments.
    """
    if len(output)!=3 or len(source_grade)!=3 or min(source_grade)<0:
        raise ValueError('Expected an X/P/fermion output and source grade')
    if any(tuple(sorted(seq))!=tuple(seq) for seq in output):
        raise ValueError('Output monomial is not in canonical order')
    if len(set(output[2]))!=len(output[2]):
        raise ValueError('Repeated Grassmann generator')
    ward.parity(generator)
    bars=[ward.B.action()[kind]['bar'] for kind in 'xpf']
    result={}
    for mon,coefficient in generator.items():
        if not any(coefficient):
            continue
        candidates=set()
        for contracted in itertools.product(*(submultisets(seq) for seq in mon)):
            if sum(map(len,contracted))%2!=1:
                continue
            remaining=tuple(remove(seq,part) for seq,part in zip(mon,contracted))
            rest=tuple(remove(seq,part) for seq,part in zip(output,remaining))
            if any(seq is None for seq in rest):
                continue
            contacts=(tuple(bars[1][i] for i in contracted[1]),
                      tuple(bars[0][i] for i in contracted[0]),
                      tuple(bars[2][i] for i in contracted[2]))
            candidate=tuple(tuple(sorted(a+b)) for a,b in zip(rest,contacts))
            if tuple(map(len,candidate))!=tuple(source_grade):
                continue
            if len(set(candidate[2]))!=len(candidate[2]):
                continue
            candidates.add(candidate)
        for candidate in candidates:
            value=ward.product({mon:coefficient},{candidate:ward.P.ONE},
                               bracket=True,hbar=hbar).get(output,ward.P.ZERO)
            ward.P.addto(result,candidate,value)
    return ward.P.clean(result)
