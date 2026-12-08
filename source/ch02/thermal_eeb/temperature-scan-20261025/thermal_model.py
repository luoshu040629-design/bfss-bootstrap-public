"""Portable, sparse assembly of all 139-channel thermal EEB constraints.

Fixed radii preserve factorization exactly. The optional free-radius model is
an explicitly labelled outer moment relaxation, not an exact factorization SDP.
"""
from pathlib import Path
from fractions import Fraction
import json
import numpy as np
from scipy import sparse


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def number(s):
    return float(str(s).replace('D', 'e').replace('d', 'e'))


def unpack(v, n, dual=False):
    a = np.zeros((n, n)); i, j = np.tril_indices(n)
    a[i, j] = np.asarray(v) / np.where((i != j) & dual, 2., 1.)
    a[j, i] = a[i, j]
    return a


class Coordinates:
    def __init__(self, n, radius):
        self.original = n; self.n = n; self.radius = radius
        self.powers = {}; self.mixed = {}; self.products = {}; self.max_power = 1

    def allocate(self, table, key):
        if key not in table:
            table[key] = self.n; self.n += 1
        return table[key]

    def term(self, power, column):
        if self.radius is not None:
            return column, float(Fraction(self.radius) ** power)
        self.max_power = max(self.max_power, power)
        if column is None:
            return (None, 1.) if power == 0 else (self.allocate(self.powers, power), 1.)
        if power == 0:
            return column, 1.
        return self.allocate(self.mixed, (power, column)), 1.

    def relaxation_cones(self):
        if self.radius is not None:
            return []
        k = self.max_power
        involved = sorted({j for _, j in self.mixed})
        basis = [('r', p) for p in range(k + 1)] + [('z', j) for j in involved]

        def product(a, b):
            if a[0] == b[0] == 'r':
                return self.term(a[1] + b[1], None)[0]
            if a[0] == b[0] == 'z':
                return self.allocate(self.products, tuple(sorted((a[1], b[1]))))
            r, z = (a, b) if a[0] == 'r' else (b, a)
            return self.term(r[1], z[1])[0]

        full = [product(a, b) for i, a in enumerate(basis) for b in basis[:i + 1]]
        # Stieltjes localizer for x2 >= 0, using the same scalar moments.
        localizer = [self.term(i + j + 1, None)[0] for i in range(k) for j in range(i + 1)]
        return [(len(basis), full), (k, localizer)]

    def info(self):
        return dict(original=self.original, total=self.n, radius=self.radius,
                    powers={str(k): v for k, v in self.powers.items()},
                    mixed=[[k, j, v] for (k, j), v in self.mixed.items()],
                    products=[[i, j, v] for (i, j), v in self.products.items()])


def assemble(data, temperature, radius=None, energy_positive=True):
    data = Path(data); meta = read(data / 'manifest.json')
    coords = Coordinates(meta['Variables'], radius)
    beta = 1. / float(Fraction(temperature))

    def chunk(name):
        raw = read(data / name); ii = []; jj = []; vv = []; b = np.zeros(raw['rows'])
        for kind in ('matrix', 'constant'):
            for term in raw[kind]:
                power = term['radius_power']; scale = beta ** term['beta_power']
                for pos, value in zip(term['positions'], term['values']):
                    row = pos[0] - 1
                    col, factor = coords.term(power, pos[1] - 1 if kind == 'matrix' else None)
                    value = number(value) * scale * factor
                    if col is None:
                        b[row] += value
                    else:
                        ii.append(row); jj.append(col); vv.append(value)
        return ii, jj, vv, b

    def group(names):
        ii = []; jj = []; vv = []; centers = []; offset = 0
        for name in names:
            i, j, v, b = chunk(name)
            ii.extend(q + offset for q in i); jj.extend(j); vv.extend(v); centers.append(b)
            offset += len(b)
        return ii, jj, vv, np.concatenate(centers)

    eq = group(meta['EqualityFiles']); psd = group(meta['PSDFiles']); obs = chunk('observables.json')
    lifts = coords.relaxation_cones()
    n = coords.n

    def matrix(q):
        i, j, v, b = q
        return sparse.coo_matrix((v, (i, j)), shape=(len(b), n)).tocsr(), b

    E, h = matrix(eq); G, f = matrix(psd); O, o0 = matrix(obs)
    dims = list(meta['Dimensions'])
    extra_g = []; extra_f = []
    if energy_positive:
        extra_g.append(O[0]); extra_f.append(o0[:1]); dims.append(1)
    for dim, entries in lifts:
        rows = [i for i, j in enumerate(entries) if j is not None]
        cols = [j for j in entries if j is not None]
        extra_g.append(sparse.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(entries), n)).tocsr())
        extra_f.append(np.array([float(j is None) for j in entries])); dims.append(dim)
    if extra_g:
        G = sparse.vstack([G] + extra_g, format='csr'); f = np.concatenate([f] + extra_f)
    info = dict(temperature=temperature, radius=radius, radius_mode='fixed-exact' if radius is not None else 'free-outer-relaxation',
                variables=n, equalities=E.shape[0], cones=len(dims), source_cones=len(meta['Dimensions']),
                channels=meta['Channels'], dimensions=dims, energy_positive=energy_positive,
                coordinate_map=coords.info(), matrix_log_order=[meta['RadauM'], meta['RootK']],
                no_psd_projection=True, gauss_included=False, ground_state_ward_included=False,
                zero_temperature_c_psd_included=False, source=meta['Source'])
    return E, h, G, f, O, o0, info


def memory_estimate(E, G, info):
    n = info['variables']; dense = 8 * n * n
    storage = sum(a.data.nbytes + a.indices.nbytes + a.indptr.nbytes for a in (E, G))
    return dict(sparse_matrix_bytes=storage, equality_nnz=E.nnz, psd_gradient_nnz=G.nnz,
                one_dense_schur_gib=dense / 2**30,
                planning_peak_gib=(3 * dense + 8 * storage) / 2**30 + (4 if n > 10000 else .25),
                estimate_is_not_measured_solver_peak=True, recommended_slurm_memory='128G')
