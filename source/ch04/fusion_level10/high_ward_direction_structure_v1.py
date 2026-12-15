"""Necessary PSD zero-row relations, applied ONLY to homogeneous directions."""
def gauge_row(raw, powers, F):
    arow, brow = {}, {}
    for k, pair in raw:
        if not k:
            continue  # The affine constant is deliberately excluded from C(d).
        a, b = map(F, pair)
        if powers[k-1]:
            a, b = 2*b, a
        if a:
            arow[k-1] = arow.get(k-1, F(0)) + a
        if b:
            brow[k-1] = brow.get(k-1, F(0)) + b
    arow = {k:v for k,v in arow.items() if v}
    brow = {k:v for k,v in brow.items() if v}
    if arow and brow:
        raise ValueError('This row does not share the existing rational radical gauge; do not split it into extra equations')
    return (0, arow) if not brow else (1, brow)

def structural_zero_indices(diagonal_images):
    return [i for i, row in enumerate(diagonal_images) if not any(row)]

def incident_entries(rows, zero_indices):
    zero = set(zero_indices)
    return [row for row in rows if row[0] in zero or row[1] in zero]

def rational_kernel(rows, width, F, Matrix):
    if not rows:
        identity = Matrix(width, width)
        for i in range(width):
            identity[i,i] = 1
        return identity, [], list(range(width)), []
    matrix = Matrix(len(rows), width)
    for i, item in enumerate(rows):
        for k, value in item['Row']:
            matrix[i,k] = F(value)
    reduced, rank = matrix.rref()
    pivots = [next(j for j in range(width) if reduced[i,j]) for i in range(rank)]
    free = [j for j in range(width) if j not in set(pivots)]
    kernel = Matrix(width, len(free))
    for j, k in enumerate(free):
        kernel[k,j] = 1
        for i, p in enumerate(pivots):
            kernel[p,j] = -reduced[i,k]
    assert matrix*kernel == Matrix(len(rows), len(free))
    # Keep an exact independent row set, not just a modular rank estimate.
    transposed, row_rank = matrix.transpose().rref()
    chosen = [next(j for j in range(len(rows)) if transposed[i,j]) for i in range(row_rank)]
    assert row_rank == rank
    return kernel, pivots, free, [rows[i] for i in chosen]

def rounded_pair(pair, bits, F):
    if bits is None:
        return pair
    scale = 2**bits
    def one(v):
        p, q = (int(v.p), int(v.q)) if hasattr(v, 'p') else (v.numerator, v.denominator)
        return F((2*p*scale+q)//(2*q), scale)
    return tuple(one(v) for v in pair)
