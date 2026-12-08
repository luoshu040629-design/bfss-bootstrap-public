"""Exact coordinate reduction of the reconstructed *formal* SU(3) Ward system.

This module proves equivalence relative to its input coefficient pencil.  It
does not prove operator identities from finite-field sampling, or admit the
Ward forms on the physical ground-state domain.  Those gates remain separate.
"""
from fractions import Fraction as F

ZERO = (F(0), F(0))
ONE = (F(1), F(0))


def affine_checked(affine, dimension):
    constant, terms = affine
    assert len(constant) == 2
    assert all(isinstance(q, (int, F)) for q in constant)
    constant = tuple(map(F, constant))
    result = []
    previous = -1
    for index, value in terms:
        assert isinstance(index, int) and previous < index < dimension
        assert len(value) == 2 and all(isinstance(q, (int, F)) for q in value)
        value = tuple(map(F, value))
        assert value != ZERO, 'zero coefficient should have been omitted'
        result.append((index, value))
        previous = index
    return constant, result


def eliminate_formal_ward(pencil):
    """Use Ward-first unit pivots, checking every row before eliminating them.

    The unit rows prove the exact equality rank; containment of every Ward row
    in their span proves that setting those coordinates to zero is equivalent
    to the entire supplied homogeneous Ward system. No numerical rank is used.
    """
    assert pencil['Schema'] == 'SU3-reconstructed-pencil-v1'
    assert not pencil['WardConstraintsApplied']
    dimension = pencil['NormalizedDimension']
    pivots = pencil['OriginalPivots']
    free_original = pencil['FreeOriginalCoordinates']
    identity = pencil['IdentityCoordinate']
    assert dimension == len(free_original)
    assert len(pivots) == pencil['OriginalRank']
    assert free_original == [i for i in range(len(pivots)) if i != identity]
    normalized_index = {old: new for new, old in enumerate(free_original)}
    forms = [affine_checked(a, dimension) for a in pencil['OriginalRealForms']]
    ward_rows = {}
    for item in pencil['ProposedWardForms']:
        row = 2 * item['FormIndex']
        for offset, part in enumerate(('Re', 'Im')):
            assert row + offset not in ward_rows, 'duplicate Ward form index'
            value = affine_checked(item[part], dimension)
            assert value == forms[row + offset], 'Ward and original-form maps disagree'
            ward_rows[row + offset] = value
    assert ward_rows, 'no Ward forms supplied'
    ward_coordinates = []
    witnesses = []
    for old, row in enumerate(pivots):
        if row not in ward_rows:
            continue
        assert old != identity, 'normalization is in the Ward span'
        coordinate = normalized_index[old]
        assert ward_rows[row] == (ZERO, [(coordinate, ONE)]), 'Ward pivot is not a unit row'
        ward_coordinates.append(coordinate)
        witnesses.append(dict(OriginalRealRow=row, NormalizedCoordinate=coordinate))
    ward_set = set(ward_coordinates)
    for row, (constant, terms) in ward_rows.items():
        assert constant == ZERO, ('inhomogeneous Ward row', row)
        assert all(index in ward_set for index, _ in terms), ('Ward outside proven span', row)
    retained = [i for i in range(dimension) if i not in ward_set]
    reduced_index = {old: new for new, old in enumerate(retained)}

    def substitute(affine):
        constant, terms = affine_checked(affine, dimension)
        reduced = [(reduced_index[i], q) for i, q in terms if i not in ward_set]
        # Verify the inverse coordinate bookkeeping for every retained term.
        assert [(retained[i], q) for i, q in reduced] == [(i, q) for i, q in terms if i not in ward_set]
        return constant, reduced

    reduced_forms = [substitute(a) for a in forms]
    assert all(reduced_forms[row] == (ZERO, []) for row in ward_rows)
    blocks = []
    for block in pencil['Blocks']:
        entries = [(i, j, substitute(re), substitute(im)) for i, j, re, im in block['Entries']]
        assert [(i, j) for i, j, _, _ in entries] == [
            (i, j) for i in range(len(block['Rows'])) for j in range(i, len(block['Rows']))]
        assert all(im == (ZERO, []) for i, j, _, im in entries if i == j)
        blocks.append(dict(block, Entries=entries))
    back_map = []
    for old in range(len(pivots)):
        if old == identity:
            back_map.append((ONE, []))
        else:
            coordinate = normalized_index[old]
            back_map.append((ZERO, [] if coordinate in ward_set else [(reduced_index[coordinate], ONE)]))
    proof = dict(
        ExactRank=len(ward_coordinates), UnitPivotWitnesses=witnesses,
        OriginalRealWardRows=len(ward_rows), AllWardRowsChecked=True,
        AllWardRowsVanishExactly=True, NormalizedDimension=dimension,
        ReducedDimension=len(retained), RetainedNormalizedCoordinates=retained,
        NormalizedCoordinateMap=[reduced_index.get(i) for i in range(dimension)],
        OriginalRankCoordinateBackMap=back_map,
        EquivalenceScope='the supplied reconstructed formal coefficient system',
        PhysicalDomainAdmissionProven=False,
    )
    out = dict(pencil)
    out.update(
        Schema='SU3-formal-Ward-reduced-pencil-v1',
        Blocks=blocks, OriginalRealForms=reduced_forms,
        ProposedWardForms=[dict(item, Re=substitute(item['Re']), Im=substitute(item['Im']),
                               Applied=True, PhysicalDomainAdmitted=False)
                           for item in pencil['ProposedWardForms']],
        Observables={name: substitute(value) for name, value in pencil['Observables'].items()},
        Dimension=len(retained), WardEliminationProof=proof,
        WardConstraintsApplied=True,
        WardApplicationScope='formal candidate equations only',
        DomainAdmissionPending=True, SDPReady=False,
    )
    return out
