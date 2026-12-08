"""Reconstruct the unscaled matrix pencils on the exact fixed-radius affine chart."""
import gzip
import json
import math
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from reduce_n8_fixed_rows_20261120 import ROOT, SOURCE, N, SquareClasses, chunks, echelon, fmpq, product_class, read, scalar, substitute, write
TARGET='17/40'
PHYSICAL_N=8


def chart_from(folder):
    witness = read(folder / 'rank-witness.json')['free_columns']
    numbering = {col: k + 1 for k, col in enumerate(witness)}
    numbering[N] = 0
    chart = []
    with gzip.open(folder / 'affine-chart.jsonl.gz', 'rt') as stream:
        for line in stream:
            d, row = json.loads(line)
            chart.append((d, [(numbering[int(k)], fmpq(s)) for k, s in row.items()]))
    assert len(chart) == N
    chart.append((1, [(0, fmpq(1))]))
    return witness, chart


def project(row, chart):
    values = {}
    for col, label in row.items():
        r, q = scalar(label)
        if not q:
            continue
        d, expansion = chart[col]
        rad = product_class(r, d)
        factor = math.gcd(r, d) * q
        for k, a in expansion:
            key = k, rad
            v = values.get(key, 0) + factor * a
            if v:
                values[key] = v
            else:
                values.pop(key, None)
    return [[k, rad, str(q)] for (k, rad), q in sorted(values.items())]


@lru_cache(None)
def factors(squarefree):
    from sympy import factorint
    f = factorint(squarefree)
    assert all(e == 1 for e in f.values())
    return tuple(map(int, f))


def echelon_mod(rows, n, p, roots):
    basis = {}
    selection = []
    for label, row in rows:
        v = [0] * n
        for col, rad, q in row:
            v[col] += int(q.numerator) * pow(int(q.denominator), -1, p) * roots[rad]
        v = [a % p for a in v]
        for k, old in sorted(basis.items()):
            if v[k]:
                w = v[k]
                v = [(a - w*b) % p for a,b in zip(v,old)]
        k = next((i for i,a in enumerate(v) if a), None)
        if k is not None:
            inv = pow(v[k], -1, p)
            basis[k] = [(a * inv) % p for a in v]
            selection.append(label)
            if len(basis) == n:
                break
    return sorted(basis), selection


def common_kernel(dim, triangle):
    from sympy import isprime, sqrt_mod
    rows = defaultdict(list)
    radicals = set()
    active = set()
    for i,j,entries in triangle:
        for k,r,s in entries:
            q = fmpq(s)
            radicals.add(r)
            rows[k,i].append((j,r,q))
            if i != j:
                rows[k,j].append((i,r,q))
            active.update((i,j))
    primes = sorted({p for r in radicals for p in factors(r)})
    step = 8 * math.prod(p for p in primes if p != 2)
    trial = (2**31 // step + 1) * step + 1
    while not isprime(trial):
        trial += step
    roots = {p: int(sqrt_mod(p, trial)) for p in primes}
    images = {r: math.prod(roots[p] for p in factors(r)) % trial for r in radicals}
    ordered = sorted(rows.items(),key=lambda item: (len(item[1]), item[0]))
    pivots, source = echelon_mod(ordered, dim, trial, images)
    free = sorted(set(range(dim)).difference(pivots))
    missing = sorted(set(range(dim)).difference(active))
    # A nonzero modular minor proves independence over the original number field.
    # Any exact kernel vectors proved below give the opposite rank inequality.
    extra = sorted(set(free).difference(missing))
    vectors = [{i:'1'} for i in missing]
    if extra:
        import sympy as sp
        def exact(s):
            return sp.Rational(int(s.numerator), int(s.denominator))
        def exact_row(label):
            row = [sp.S.Zero] * dim
            for j,r,q in rows[label]:
                row[j] += exact(q)*sp.sqrt(r)
            return row
        M = sp.Matrix([exact_row(label) for label in source])
        from sympy.polys.matrices import DomainMatrix
        lhs = DomainMatrix.from_Matrix(M[:,pivots], extension=True).to_field()
        rhs = DomainMatrix.from_Matrix(-M[:,extra], extension=True).to_field()
        lhs, rhs = lhs.unify(rhs)
        try:
            sol, den = lhs.solve_den(rhs)
            solution = sol.to_Matrix() / lhs.domain.to_sympy(den)
        except AttributeError:
            # SymPy 1.9 (used by the Python-3.6 cluster runtime) lacks
            # DomainMatrix.solve_den; solve the same exact field system via
            # the Matrix implementation instead.
            solution = M[:,pivots].gauss_jordan_solve(-M[:,extra])[0]
        relevant = {j for j in pivots if any(solution[pivots.index(j),:])} | set(extra)
        for a,j in enumerate(extra):
            v = {j:sp.S.One}
            v.update({i:solution[h,a] for h,i in enumerate(pivots) if solution[h,a]})
            for row in rows.values():
                total = sum(exact(q)*sp.sqrt(r)*v[c] for c,r,q in row if c in relevant and c in v)
                if total != 0 and sp.expand(total) != 0 and sp.simplify(total) != 0:
                    raise ValueError('Candidate common null-vector failed original coefficient replay')
            vectors.append({i:str(vv) for i,vv in v.items()})
    assert len(vectors) == dim - len(pivots)
    return dict(order=dim, reduced_order=len(pivots), retained_rows=pivots, null_vectors=vectors,
                prime=trial, images_of_prime_square_roots=roots, independent_coefficient_rows=source,
                coordinate_axes_proved_zero=missing, all_vectors_exact=True)


def flat_coordinates(out, proofs, objective, n):
    """Select a coordinate section only after proving the full pencil and K are constant along its kernel."""
    gram_rows = []
    for b in proofs:
        with gzip.open(out / ('block-%02d.json.gz' % b['block']),'rt') as stream:
            triangle = json.load(stream)
        for i,j,entry in triangle:
            row = [(k,r,fmpq(q)) for k,r,q in entry if k]
            if row:
                gram_rows.append(row)
    c = [(k,r,fmpq(q)) for k,r,q in objective if k]
    gauge = SquareClasses()
    try:
        for i,row in enumerate(gram_rows + [c],1):
            for k,r,q in row:
                gauge.link(-i,k,r)
    except ArithmeticError:
        from sympy import isprime, sqrt_mod
        radicals = {r for row in gram_rows for k,r,q in row}
        prime_factors = sorted({p for r in radicals for p in factors(r)})
        step = 8*math.prod(p for p in prime_factors if p != 2)
        p = (2**31 // step + 1)*step + 1
        while not isprime(p):
            p += step
        images = {s:int(sqrt_mod(s,p)) for s in prime_factors}
        roots = {r:math.prod(images[s] for s in factors(r)) % p for r in radicals}
        def embedded(row):
            v = defaultdict(int)
            for k,r,q in row:
                v[k] += int(q.numerator)*pow(int(q.denominator),-1,p)*roots[r]
            return {k:x%p for k,x in v.items() if x%p}
        order = {k:k for k in range(1,n+1)}
        encoded = [(i,embedded(row)) for i,row in enumerate(gram_rows)]
        encoded.sort(key=lambda item:len(item[1]))
        basis,_ = echelon(encoded,order,p)
        active = {k for row in gram_rows for k,_,_ in row}
        if set(basis)!=active:
            raise ArithmeticError('Non-coordinate algebraic flat directions require exact multi-radical reconstruction.')
        assert all(k in active for k,r,q in c)
        return dict(retained_coordinates=sorted(active),section_sets_to_zero=sorted(set(order)-active),
                    exact_rank=len(active),kernel_dimension=n-len(active),source_gradient_rows=len(gram_rows),
                    prime=p,images_of_prime_square_roots=images,objective_exactly_invariant=True,
                    all_physical_pencils_exactly_invariant=True,
                    map='Only absent coordinate axes are removed. A nonzero modular minor proves independence of all remaining coordinate columns.')
    ds = [gauge.find(j)[1] for j in range(n+1)]
    def rational(row, index):
        t = gauge.find(-index)[1]
        vec = {}
        for j,r,q in row:
            sq = r*ds[j]*t
            factor = math.isqrt(sq)
            assert factor*factor == sq
            vec[j] = vec.get(j,0) + q*factor/t
        return {j:v for j,v in vec.items() if v}
    rows = [(i,rational(row,i)) for i,row in enumerate(gram_rows,1)]
    rows.sort(key=lambda item:len(item[1]))
    order = {j:j for j in range(1,n+1)}
    _, candidates = echelon(rows,order,2147483647)
    chosen = {i for i,j in candidates}
    basis, pivots = echelon(((i,row) for i,row in rows if i in chosen),order)
    retained = sorted(basis)
    invisible = sorted(set(order)-set(retained))
    kernel = {j:{j:fmpq(1)} for j in invisible}
    for j in reversed(retained):
        kernel[j] = {k:-v for k,v in substitute(basis[j],kernel).items()}
    assert all(not substitute(row,kernel) for _,row in rows)
    dc = rational(c,len(gram_rows)+1)
    if substitute(dc,kernel):
        raise ArithmeticError('K varies along an exactly PSD-invisible direction.')
    return dict(retained_coordinates=retained,section_sets_to_zero=invisible,
                scales=ds,scaled_kernel_rows={j:{k:str(v) for k,v in row.items()} for j,row in kernel.items() if row},
                exact_rank=len(retained),kernel_dimension=len(invisible),source_gradient_rows=len(rows),
                objective_exactly_invariant=True,all_physical_pencils_exactly_invariant=True,
                map='u_j=sqrt(scales[j])*v_j for null-space proofs only. Solver uses the original u chart with the listed section coordinates set to zero.')


def main():
    folder = ROOT / 'full-fixed-source'
    gram = ROOT / 'exact-gram'
    audit = read(folder / 'rank-audit.json')
    comparison = read(ROOT / 'gram-source-comparison.json')
    assert audit['full_recompiled_rank_established'] and audit['remaining_explicit_rows'] == 0
    assert comparison['entries'] == 8012 and not comparison['over_1e_7'] and not comparison['exact_archived_disagreements']
    witness, chart = chart_from(folder)
    sd = {i:s for i,k,s in read(SOURCE / 'coefficients.json')}
    out = ROOT / 'exact-pencils'
    out.mkdir(exist_ok=True)
    obj_id, obj, is_exact = next(chunks(SOURCE,'objective-[0-9]*.json',sd))
    assert obj_id == 1 and is_exact
    objective = project(obj,chart)
    dims = read(gram/'rows-ready.json')['physical_dimensions']
    gd = dict(enumerate(read(gram / 'scalar-dictionary.json'),1))
    it = chunks(gram,'packed-[0-9]*.json',gd,True)
    audits = []
    index = 0
    for b, dim in enumerate(dims,1):
        triangle = []
        for i in range(dim):
            for j in range(i+1):
                pos,row,_ = next(it)
                index += 1
                assert pos == index
                entry = project(row,chart)
                if entry:
                    triangle.append([i,j,entry])
        path = out / ('block-%02d.json.gz' % b)
        with gzip.open(path,'wt') as stream:
            json.dump(triangle,stream,separators=(',',':'))
        proof = common_kernel(dim,triangle)
        proof.update(block=b,triangle_sha256=sha256(path.read_bytes()).hexdigest())
        audits.append(proof)
        write(out/'kernel-progress.json',audits)
        print('exact pencil',b,'/',len(dims),'order',dim,'common nullity',len(proof['null_vectors']),flush=True)
    assert next(it,None) is None and index == 8012
    flats=flat_coordinates(out,audits,objective,len(witness))
    write(out/'model.json',dict(N=globals().get('PHYSICAL_N',8),x2=globals().get('TARGET','17/40'),objective=objective,objective_sense='minimize K',
         free_source_columns=witness,chart_sha256=audit['exact_chart_sha256'],physical_dimensions=dims,
         entries='Lower triangle. [i,j,[[k,r,q],...]], contribution q*sqrt(r)*u[k]; u[0]=1.',
         common_kernel_proofs=audits,reduced_order_sum=sum(b['reduced_order'] for b in audits),flat_coordinate_proof=flats))


if __name__=='__main__':
    main()
