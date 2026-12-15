"""Screen RHS columns before CRT, with an exact certificate for every column.

This is a local projection-span screen, not the global physical Ward-rank
screen: auxiliary columns, released directions and old equalities are not
eliminated here. A bad-prime rank loss falls back to full projection.
"""
import time
try:
    from .high_ward_crt_projection import project_batch, split_primes, InverseCache, MatrixPlan
    from .high_ward_modular_left import FourSplitField
    from .high_ward_q4_linear import solve_columns, faithful
except ImportError:
    from high_ward_crt_projection import project_batch, split_primes, InverseCache, MatrixPlan
    from high_ward_modular_left import FourSplitField
    from high_ward_q4_linear import solve_columns, faithful


class SpanNotCertified(Exception):
    pass


def pivot_columns(rows, prime):
    from flint import nmod_mat
    reduced, rank = nmod_mat(rows, prime).rref()
    pivots = []
    for i in range(rank):
        pivots.append(next(j for j in range(reduced.ncols()) if int(reduced[i, j])))
    assert len(set(pivots)) == rank
    return pivots


def multiply_columns(matrix, columns, Q):
    """Q4 rectangular matrix product through the faithful rational action."""
    from flint import fmpq, fmpq_mat
    width = len(matrix[0])
    assert width and all(len(row) == width for row in matrix)
    assert all(len(column) == width for column in columns)
    rhs = fmpq_mat(4 * width, len(columns))
    for j, column in enumerate(columns):
        for i, q in enumerate(column):
            for u, a in enumerate(q):
                rhs[4 * i + u, j] = fmpq(str(a))
    product = faithful(matrix) * rhs
    return [[Q.parse([str(product[4 * i + u, j]) for u in range(4)])
             for i in range(len(matrix))] for j in range(len(columns))]


def project_batch_screened(matrices, provider, exact_provider, Q, *,
                           subset_provider=None, prime_iterator=None, cache=None,
                           progress=lambda *a, **k: None, max_primes=256):
    from finite_field import sqrt_mod
    started = time.monotonic()
    cache = cache or InverseCache()
    iterator = iter(prime_iterator if prime_iterator is not None else split_primes())
    seen = []
    exact = None
    relation = None
    screen_rhs = None
    screen_skipped = []

    def primes():
        for p in seen:
            yield p
        while True:
            p = next(iterator)
            seen.append(p)
            yield p

    def all_exact():
        nonlocal exact
        if exact is None:
            exact = exact_provider()
        return exact

    for _ in range(max_primes):
        p = next(iterator)
        seen.append(p)
        field = FourSplitField(p, sqrt_mod(2, p), sqrt_mod(-1, p))
        try:
            screen_rhs = provider(field)
            assert len(screen_rhs) == len(matrices)
            count = len(screen_rhs[0])
            assert count and all(len(part) == count for part in screen_rhs)
            assert all(len(col) == len(matrix) for part, matrix in zip(screen_rhs, matrices) for col in part)
            # One split embedding supplies a lower rank bound, never a proof
            # that the remaining characteristic-zero columns are redundant.
            rows = [[field.parse(part[j][i])[0] for j in range(count)]
                    for part, matrix in zip(screen_rhs, matrices) for i in range(len(matrix))]
            selected = pivot_columns(rows, p)
            selected_rows = (pivot_columns([[row[j] for row in rows] for j in selected], p)
                             if selected else [])
            assert len(selected_rows) == len(selected)
            break
        except ZeroDivisionError:
            screen_skipped.append(p)
        finally:
            field.clear()
    else:
        raise RuntimeError('No valid screening prime; no equations released')

    def full_provider(field):
        return screen_rhs if field.p == p else provider(field)

    def chosen_exact():
        nonlocal relation
        original = all_exact()
        assert len(original) == len(matrices) and all(len(part) == count for part in original)
        rows_exact = [[part[j][i] for j in range(count)]
                      for part, matrix in zip(original, matrices) for i in range(len(matrix))]
        if not selected:
            if any(any(q) for row in rows_exact for q in row):
                raise SpanNotCertified('Zero modular rank hid nonzero exact RHS columns')
            relation = []
        else:
            square = [[rows_exact[i][j] for j in selected] for i in selected_rows]
            rhs = [[rows_exact[i][j] for i in selected_rows] for j in range(count)]
            relation, _ = solve_columns(square, rhs, Q)
            selected_matrix = [[row[j] for j in selected] for row in rows_exact]
            recovered = multiply_columns(selected_matrix, relation, Q)
            if recovered != [list(column) for column in zip(*rows_exact)]:
                raise SpanNotCertified('Bad-prime RHS span failed exact all-column replay')
        return [[part[j] for j in selected] for part in original]

    failure = None
    if len(selected) == count:
        result, proof = project_batch(matrices, full_provider, all_exact, Q,
                                     prime_iterator=primes(), cache=cache,
                                     progress=progress, max_primes=max_primes)
    else:
        try:
            if not selected:
                chosen_exact()
                result = [[[Q.ZERO] * len(matrix) for _ in range(count)] for matrix in matrices]
                proof = dict(Passed=True, AllCharacteristicZeroEquationsReplayed=True,
                             Backend='exact-zero-RHS-span', CRTPrimes=[], ExactRHSProviderCalls=1)
            else:
                def chosen(field):
                    if field.p == p:
                        return [[part[j] for j in selected] for part in screen_rhs]
                    if subset_provider is not None:
                        return subset_provider(field, selected)
                    return [[part[j] for j in selected] for part in provider(field)]

                partial, proof = project_batch(matrices, chosen, chosen_exact, Q,
                                               prime_iterator=primes(), cache=cache,
                                               progress=progress, max_primes=max_primes)
                # Preserve the complete public output contract: all original
                # columns, including non-pivots, are returned and certified.
                result = [multiply_columns([list(row) for row in zip(*part)], relation, Q)
                          for part in partial]
            assert all(MatrixPlan(matrix, Q, cache).exact_replay(rhs, sol)
                       for matrix, rhs, sol in zip(matrices, all_exact(), result)), 'Full screened projection replay'
        except SpanNotCertified as error:
            failure = str(error)
            progress('screen-rank-loss-fallback-to-full-projection', Reason=failure)
            result, proof = project_batch(matrices, full_provider, all_exact, Q,
                                         prime_iterator=primes(), cache=cache,
                                         progress=progress, max_primes=max_primes)

    proof.update(RHSScreenScope='local-projection-span-only', GlobalPhysicalRankScreen=False,
                 ScreeningPrime=p, ScreeningSkippedPrimes=screen_skipped,
                 ScreeningEmbedding=0, OriginalRHSColumns=count,
                 TentativeSelectedRHSColumns=selected,
                 CRTColumnsPerTarget=len(selected) if failure is None else count,
                 AllOriginalColumnsReturned=True, AllOriginalColumnsExactlyCertified=True,
                 ExactAllColumnSpanCertified=(len(selected) < count and failure is None),
                 ScreenFallbackReason=failure, NoSinglePrimeRankEqualityAssumed=True,
                 ScreenedTotalSeconds=time.monotonic()-started)
    return result, proof
