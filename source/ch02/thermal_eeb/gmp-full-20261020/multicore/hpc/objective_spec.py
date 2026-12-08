"""Observable indices; the physical E>=0 cone always uses original row zero."""
OBJECTIVE_ROWS = {'energy': 0, 'kinetic': 1, 'potential': 2, 'fermion': 3, 'bosonic': 4}


def with_bosonic_row(rows, constants):
    """Append K+V without changing the four source observables.

    Also works for their nonnegative coefficient-error budgets.
    """
    assert len(rows) == len(constants) == 4
    combined = dict(rows[1])
    for column, value in rows[2].items():
        combined[column] = combined.get(column, 0) + value
    return list(rows) + [combined], list(constants) + [constants[1] + constants[2]]
