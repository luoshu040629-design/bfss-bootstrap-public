"""Audit public-code common-kernel proposals on the entire formal pencil.

Reduction is exact relative to reconstructed input coefficients. Physical Ward
admission and a proof of the underlying operator identities remain separate.
"""
import numpy as np

from su3_full_20261121.vendor.bfss import reduction as Re
from su3_full_20261121.vendor.bfss.problem import Block
from verify_su3_facial_exact_20261124 import ZERO, qmod, verify_drop


def determinant_mod(matrix, prime):
    rows = [[int(x) % prime for x in row] for row in matrix]
    n = len(rows)
    assert all(len(row) == n for row in rows)
    determinant = 1
    for column in range(n):
        pivot = next((i for i in range(column, n) if rows[i][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            determinant = -determinant
        value = rows[column][column]
        determinant = determinant * value % prime
        inverse = pow(value, -1, prime)
        for i in range(column + 1, n):
            scale = rows[i][column] * inverse % prime
            if scale:
                rows[i] = [(a - scale * b) % prime for a, b in zip(rows[i], rows[column])]
    return determinant % prime


def prove_full_column_rank(block, prime):
    """A nonzero minor modulo p rigorously proves full rank in characteristic 0.

    Denominators are inverted explicitly, so bad primes cannot pass silently.
    The minor is selected from all coefficient matrices, without compression.
    """
    n = len(block.rows)
    p, ip, sqrt2 = prime
    matrices = {}
    for i, j, re, im in block.entries:
        real = {'constant': re[0], **dict(re[1])}
        imaginary = {'constant': im[0], **dict(im[1])}
        for key in set(real) | set(imaginary):
            a, b = real.get(key, ZERO), imaginary.get(key, ZERO)
            assert i != j or b == ZERO
            if a == ZERO and b == ZERO:
                continue
            matrix = matrices.setdefault(key, np.zeros((n, n), dtype=np.int64))
            ar, bi = qmod(a, p, sqrt2), qmod(b, p, sqrt2) * ip % p
            matrix[i, j] = (matrix[i, j] + ar + bi) % p
            if i != j:
                matrix[j, i] = (matrix[j, i] + ar - bi) % p
    keys = sorted(matrices, key=str)
    stack = np.vstack([matrices[key] for key in keys]) if keys else np.zeros((0, n), dtype=np.int64)
    selected, _ = Re._pivots(stack, p)
    assert len(selected) == n, 'pencil still has an unaccounted common kernel'
    minor = stack[selected, :]
    determinant = determinant_mod(minor, p)
    assert determinant != 0
    return dict(Passed=True, RankExact=n, KernelDimensionExact=0,
                Method='nonzero full-column minor under an exact finite-field homomorphism',
                Prime=int(p), SqrtMinusOne=int(ip), SqrtTwo=int(sqrt2),
                NonzeroMinorDeterminantModuloPrime=determinant,
                SelectedStackRows=[[str(keys[t // n]), t % n] for t in selected],
                MinorResidues=minor.tolist(), DenominatorsInvertible=True)


def reduce_formal_pencil(pencil, primes, report=lambda **info: None):
    assert pencil['Schema'] == 'SU3-formal-Ward-reduced-pencil-v1'
    assert pencil['WardEliminationProof']['AllWardRowsVanishExactly']
    assert pencil['WardConstraintsApplied'] and not pencil['CommonKernelReductionApplied']
    assert not pencil['SDPReady'] and pencil['DomainAdmissionPending']
    blocks, proofs = [], []
    for index, item in enumerate(pencil['Blocks']):
        block = Block(item['Frame'], item['Rows'], item['Entries'])
        assert len(set(block.rows)) == len(block.rows), 'duplicate row labels'
        proposed, removed = Re.facial([block], primes[:2])
        names = set(removed.get(block.family, []))
        drop = [i for i, name in enumerate(block.rows) if name in names]
        proof = verify_drop(block, drop, primes[0], Re._pivots)
        keep = proof['Keep']
        if not drop:
            proof['FullRankWitness'] = prove_full_column_rank(block, primes[0])
            proof.update(RankExact=len(block.rows), KernelDimensionExact=0)
        if keep:
            assert len(proposed) == 1
            candidate = proposed[0]
            assert candidate.rows == [block.rows[i] for i in keep]
            row_map = {old: new for new, old in enumerate(keep)}
            expected = [(row_map[i], row_map[j], re, im)
                        for i, j, re, im in block.entries if i in row_map and j in row_map]
            assert candidate.entries == expected
            # The reduced pencil must itself have no common zero direction.
            proof['ReducedFullRankWitness'] = (proof['FullRankWitness'] if not drop else
                                              prove_full_column_rank(candidate, primes[0]))
            blocks.append(dict(item, Rows=candidate.rows, Entries=candidate.entries))
        else:
            assert not proposed
        proof.update(Frame=item['Frame'], InputRows=len(block.rows), OutputRows=len(keep))
        proofs.append(proof)
        report(Block=index + 1, TotalBlocks=len(pencil['Blocks']), Frame=item['Frame'],
               RemovedDirections=len(drop), ExactCoefficientPencilProofPassed=True)
    out = dict(pencil)
    out.update(Schema='SU3-formal-facial-reduced-pencil-v1',
               PreFacialBlocks=pencil['Blocks'], Blocks=blocks, CommonKernelProofs=proofs,
               CommonKernelReductionApplied=True,
               CommonKernelEquivalenceScope='the reconstructed formal Ward-constrained pencil',
               DomainAdmissionPending=True, SDPReady=False)
    return out
