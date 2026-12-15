"""Exact sparse chart transport, including dense rows and complex phases."""


def compile_chart(chart, dimension):
    assert all(len(row) == dimension for row in chart)
    return tuple(tuple((j, q) for j, q in enumerate(row) if any(q))
                 for row in chart)


def transport(columns, chart, Q):
    """Return sparse output columns; never infer zeros from a support union."""
    result = []
    for column in columns:
        assert len(column) == len(chart)
        out = {}
        for coefficient, row in zip(column, chart):
            if not any(coefficient):
                continue
            for j, entry in row:
                value = Q.add(out.get(j, Q.ZERO), Q.mul(coefficient, entry))
                if any(value):
                    out[j] = value
                else:
                    out.pop(j, None)
        result.append(out)
    return result
