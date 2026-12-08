"""Two-time Gram moment pencils and weak Heisenberg equations on the moving leg."""
from close_exact_dynamics import dec
from fermionic_kinematics import ONE, ZERO, Q2, plus


def make_basis(columns, d, full):
    anchors = list(range(d)) if full else sorted(columns)
    vectors = [{j: ONE} for j in anchors]
    pivots = list(anchors)

    def express(row):
        residual = dict(row)
        coordinates = {}
        for k, (pivot, v) in enumerate(zip(pivots, vectors)):
            if pivot in residual:
                coeff = residual[pivot]
                plus(residual, v, -coeff)
                coordinates[k] = coeff
        if residual:
            pivot = min(residual)
            coeff = residual[pivot]
            coordinates[len(vectors)] = coeff
            pivots.append(pivot)
            vectors.append({j: x / coeff for j, x in residual.items()})
        check = dict(row)
        for k, x in coordinates.items():
            plus(check, vectors[k], -x)
        assert not check
        return coordinates

    expanded = {j: tuple(express(part) for part in coefficient) for j, coefficient in columns.items()}
    return anchors, vectors, expanded


def gram_entry(matrix, left, right, d):
    if len(left) == len(right) == 1:
        i, a = next(iter(left.items()))
        j, b = next(iter(right.items()))
        if a == b == ONE:
            return matrix[i*d+j]
    out = [{}, {}]
    for i, a in left.items():
        for j, b in right.items():
            for dest, entry in zip(out, matrix[i*d+j]):
                plus(dest, entry, a*b)
    return tuple(out)


def build_path(tag, ops, generator, initial, path, T, radius, objective, scalar,
               equation, keep, full):
    from build_radial_sdp import blocks, combination, realify
    columns = {int(j): tuple(map(dec, parts)) for j, parts in generator["columns"].items()}
    assert generator["words"] == ops
    d = len(ops)
    anchors, moving, coefficients = make_basis(columns, d, full)
    a, b = len(anchors), len(moving)
    anchored = [{i: ONE} for i in anchors]
    top = [gram_entry(initial, u, v, d) for u in anchored for v in anchored]
    g0 = realify(top, a) if a else []
    mixed = []
    identity = ops.index([]) if [] in ops else None
    zero_generators = {j for j, (dr, di) in columns.items() if not dr and not di}
    for k, g in enumerate(path):
        if not full:
            # Complete the omitted moving rows by gluing along their common principal Gram.
            keep(f"path-{tag}-{k}", realify(g, d))
        if not a:
            continue
        cross = []
        for i, u in zip(anchors, anchored):
            for v in moving:
                if set(v) <= zero_generators:
                    cross.append(gram_entry(initial, u, v, d))
                elif i == identity:
                    cross.append(gram_entry(g, u, v, d))
                else:
                    cross.append((scalar(), scalar()))
        mixed.append(cross)
        bottom = realify([gram_entry(g, v, w, d) for v in moving for w in moving], b)
        # Cross is a general complex rectangular matrix.
        rr = [[cross[i*b+j][0] for j in range(b)] for i in range(a)]
        ii = [[cross[i*b+j][1] for j in range(b)] for i in range(a)]
        cross_real = blocks([[rr, [[{p: -x for p, x in e.items()} for e in line] for line in ii]], [ii, rr]])
        keep(f"mixed-{tag}-{k}", blocks([[g0, cross_real], [list(map(list, zip(*cross_real))), bottom]]))

    weights = ((Q2("1/3"),)*3, (ZERO, Q2("1/6"), Q2("1/3")), (ZERO, ZERO, Q2("1/3")))
    def integral(values, power):
        return combination(*[(w, v) for w, v in zip(weights[power], values) if w])
    for row, i in enumerate(anchors):
        for j, (dr, di) in coefficients.items():
            col = anchors.index(j)
            initial_entry = initial[i*d+j]
            for part in (0, 1):
                values = [m[row*b+col][part] for m in mixed]
                derivatives = []
                for m in mixed:
                    out = {}
                    # i K D, with D the exact coefficient matrix of [H,O].
                    for q, x in di.items():
                        plus(out, m[row*b+q][part], -x)
                    for q, x in dr.items():
                        plus(out, m[row*b+q][1-part], x if part else -x)
                    derivatives.append(out)
                final = combination((ONE, initial_entry[part]), (T, integral(derivatives, 0)))
                for power in (1, 2):
                    equation(combination((ONE, final), (-Q2(power), integral(values, power-1)),
                                         (-T, integral(derivatives, power))))
                if ops[i] == ops[j] == ["X"]:
                    assert not initial_entry[1] and initial_entry[0] == radius
                    if part == 0:
                        x_real = final
                    else:
                        pairs = [(radius, {}), (x_real, final),
                                 (x_real, {q: -v for q, v in final.items()}), (objective, {})]
                        keep(f"endpoint-XX-{tag}", realify(pairs, 2))
    return dict(full_order=4*d, anchor_basis=anchors,
                moving_basis=[[[j, v.pair()] for j, v in sorted(row.items())] for row in moving],
                mixed_order=2*(a+b), closed_columns=sorted(columns),
                full_complex_derivative_entries=d*len(columns), solved_complex_derivative_entries=a*len(columns))
