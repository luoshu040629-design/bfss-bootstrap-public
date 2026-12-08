"""Exact sparse row elimination and original-coordinate replay on the new MC slice."""
import gzip
import hashlib
import json
from fractions import Fraction

from fermionic_kinematics import DEST, HERE, ONE, ZERO, Q2, field, frozen, plus
from exact_qsqrt2 import modular_plan, split_prime


def write_map(path, mapping):
    temp = path.with_suffix(".tmp.gz")
    with gzip.open(temp, "wt") as out:
        json.dump([[[j, v.pair()] for j,v in sorted(row.items())] for row in mapping],out,separators=(",",":"))
    temp.replace(path)


def reduce_source(rows, n):
    # The constant is the final column. Pivots refer to untouched source row IDs.
    tri = {}
    selected = []
    for i,(values, c) in enumerate(rows):
        row = dict(values)
        if c:
            row[n] = c
        while row:
            pivot = min(row)
            if pivot == n:
                raise ValueError(f"Inconsistent original row {i}")
            if pivot not in tri:
                unit = ONE/row.pop(pivot)
                tri[pivot] = {j:v*unit for j,v in row.items()}
                selected.append(i)
                break
            coefficient = row.pop(pivot)
            plus(row,tri[pivot],-coefficient)
    mapping = [None]*n
    for j in reversed(range(n)):
        if j not in tri:
            mapping[j] = {j:ONE}
            continue
        row = {}
        for k,value in tri[j].items():
            if k == n:
                plus(row,{n:ONE},-value)
            else:
                plus(row,mapping[k],-value)
        mapping[j] = row
    prime,root = split_prime(2**30)
    independent,_ = modular_plan(rows,prime,root)
    if len(independent) != len(selected):
        raise ArithmeticError("Independent finite-field rank check disagrees")
    return mapping, dict(rank=len(tri),free=n-len(tri),pivot_rows=selected,
                          independent_prime=prime,independent_prime_rank=len(independent))


def replay(rows, mapping):
    n = len(mapping)
    for i,(entries,c) in enumerate(rows):
        residual = {n:c} if c else {}
        for j,v in entries.items():
            plus(residual,mapping[j],v)
        if residual:
            raise ArithmeticError(f"Nonzero exact replay in original row {i}")


def power(label):
    if label[0]=="T":
        return sum(power(m) for m in label[1:])
    return label[1].count("X")-label[1].count("P")


def main():
    path = DEST / "exact-source.json.gz"
    with gzip.open(path,"rt") as fin:
        data = json.load(fin)
    case = json.loads((HERE/"ungauged-case.json").read_text())
    a = Fraction(case["dilation"])
    radius = Fraction(case["reference_radius"])
    labels = [frozen(label) for label in data["labels"]]
    rows = [({j:field(*v) for j,v in row},field(*c)) for row,c,tag in data["rows"]]
    n = len(labels)
    xx = labels.index((("M",("X","X"),((0,1),)),"Re"))
    xp = labels.index((("M",("X","P"),((0,1),)),"Im"))
    ss = labels.index((("S",("S","S"),0),"Re"))
    free_map,trajectory = reduce_source(rows,n)
    replay(rows,free_map)
    assert free_map[ss] == {n:Q2("1/2")}
    assert any(j<n for j in free_map[xp]) and any(j<n for j in free_map[xx])
    write_map(DEST/"trajectory-map.json.gz",free_map)
    boundary = rows + [({xx: ONE},-Q2(str(radius))), ({xp:ONE},ZERO)]
    ref_map,reference = reduce_source(boundary,n)
    replay(boundary,ref_map)
    assert ref_map[xx] == {n:Q2(str(radius))} and not ref_map[xp]
    write_map(DEST/"reference-boundary-map.json.gz",ref_map)
    squeezed = [{k:v*Q2(str(a**power(label))) for k,v in row.items()}
                for (label,part),row in zip(labels,ref_map)]
    replay(rows,squeezed)
    assert squeezed[xx] == {n:Q2(str(radius*a*a))} and not squeezed[xp]
    write_map(DEST/"squeezed-initial-map.json.gz",squeezed)
    assert reference["rank"] == trajectory["rank"]+2
    report = dict(scope="L<=8 path kinematics and two initial scalar conditions",
                  variables=n, trajectory_rows=len(rows), initial_rows=len(boundary),
                  trajectory=trajectory,reference_boundary=reference,
                  labels_in="exact-source.json.gz", affine_map_constant_column=n,
                  fermionic_words=data["fermionic_word_counts"], all_rows_replayed_exactly=True,
                  physical_initial_radius=str(radius*a*a), physical_initial_Rdot="0",
                  input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  case_sha256=hashlib.sha256((HERE/"ungauged-case.json").read_bytes()).hexdigest(),
                  coefficient_field="Q(sqrt(2))", equality_row_scaling=False, free_radius_on_trajectory=True,
                  fixed_reference_radius=str(radius), full_thermal_EEB_and_high9_equivalence_established=False)
    (DEST/"elimination-audit.json").write_text(json.dumps(report,indent=2))
    print("EXACT",n,len(rows),trajectory["rank"],trajectory["free"],reference["free"],flush=True)


if __name__=="__main__":
    main()
