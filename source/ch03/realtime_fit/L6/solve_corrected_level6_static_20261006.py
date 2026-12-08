import json
import sys
from pathlib import Path
sys.path[:0] = [r'D:\CodexRuns\bfss-level8-static\python-mosek11']
import numpy as np
from scipy import sparse, linalg
import mosek

ROOT = Path('D:/CodexRuns/bfss-realtime-ungauged-radius-20261204/L6')
def read(name):
    return json.loads((ROOT / name).read_text(encoding='utf-8-sig'))
def affine(d):
    p = np.asarray(d['positions'], dtype=int).reshape(-1, 2) - 1
    return sparse.csr_matrix((d['values'], (p[:, 0], p[:, 1])), shape=d['shape']), np.array(d['constant'])
def matrix(v, n):
    m = np.zeros((n, n)); i, j = np.tril_indices(n)
    m[i, j] = v; m[j, i] = v
    return m

data = read('static-numeric-L6.json'); red = read('reduction-L6.json')
n = data['n']; piv = {r['index']-1 for r in red['rules']}
free = [i for i in range(n) if i not in piv]; lookup = {v: k for k, v in enumerate(free)}
c = np.zeros(n); rows = list(free); cols = list(range(len(free))); vals = [1.]*len(free)
for r in red['rules']:
    i = r['index'] - 1; c[i] = r['constant']
    for j, v in zip(r['free'], r['coefficients']):
        rows.append(i); cols.append(lookup[j-1]); vals.append(v)
P = sparse.csr_matrix((vals, (rows, cols)), shape=(n, len(free)))
eq = read('equalities-L6.json'); p = np.array(eq['positions']) - 1
A = sparse.csr_matrix((eq['values'], (p[:, 0], p[:, 1])), shape=eq['shape']); rhs = np.array(eq['b'])
blocks = [(b['dimension'], *affine(b['affine'])) for b in data['blocks']]
with mosek.Env() as env, env.Task(0, 0) as task:
    task.putintparam(mosek.iparam.num_threads, 2)
    task.putdouparam(mosek.dparam.optimizer_max_time, 180.)
    for par in ['intpnt_co_tol_pfeas', 'intpnt_co_tol_dfeas', 'intpnt_co_tol_rel_gap']:
        task.putdouparam(getattr(mosek.dparam, par), 1e-11)
    task.appendvars(len(free))
    task.putvarboundlist(range(len(free)), [mosek.boundkey.fr]*len(free), [0.]*len(free), [0.]*len(free))
    task.appendcons(sum(len(b) for _, _, b in blocks)); task.appendbarvars([d for d, _, _ in blocks])
    offset = 0
    for k, (d, B, b) in enumerate(blocks):
        R = B @ P; z = B @ c + b
        scale = max(1., np.max(np.abs(z)), np.max(np.abs(R.data)) if R.nnz else 0.)
        R = R / scale; z = z / scale; ii, jj = np.tril_indices(d)
        for q in range(len(z)):
            row = R.getrow(q); task.putarow(offset+q, row.indices.tolist(), row.data.tolist())
            mat = task.appendsparsesymmat(d, [int(ii[q])], [int(jj[q])], [-1. if ii[q]==jj[q] else -.5])
            task.putbaraij(offset+q, k, [mat], [1.])
            task.putconbound(offset+q, mosek.boundkey.fx, float(-z[q]), float(-z[q]))
        offset += len(z)
    task.optimize(); status = str(task.getsolsta(mosek.soltype.itr))
    x = np.array(task.getxx(mosek.soltype.itr)); full = c + P @ x
eigs = [float(linalg.eigvalsh(matrix(B @ full + b, d))[0]) for d, B, b in blocks]
res = float(np.max(np.abs(A @ full - rhs)))
passed = res <= 1e-8 and min(eigs) > -1e-7
result = {'Status': 'original-coordinate-audited-feasible' if passed else 'audit-failed',
          'SolverStatus': status, 'FreeVariables': len(free), 'StaticPSDCount': len(blocks),
          'OriginalEqualityResidual': res, 'OriginalMinimumEigenvalues': eigs,
          'MaximumPSDViolation': max(0., -min(eigs)), 'PositiveMarginRequired': False}
inv = read('model-rebuild-audit.json')['EEBInventory']
result['EEBGroupAudits'] = [dict(g, MaximumPSDViolation=max(0., -min(eigs[i-1] for i in g['PSDIndices']))) for g in inv]
np.savez_compressed(ROOT / 'static-feasibility-certificate.npz', original_values=full, free_values=x)
(ROOT / 'static-feasibility-audit.json').write_text(json.dumps(result, indent=2))
print(json.dumps(result), flush=True)
if not passed:
    raise SystemExit(2)
stem = 'ungauged-bfss-level6-x2-0p4117468457181111'
(ROOT / (stem + '-all-irrep-eeb-static-feasibility.wl')).write_text(
    '<|"Status"->"numerically-feasible-candidate","Level"->6,"Beta"->2.,"Temperature"->0.5,'
    '"X2PerDirection"->0.4117468457181111,"IndependentOriginalCoordinateAudit"->True|>')
(ROOT / 'static-replay.json').write_text(json.dumps({'values': full.tolist()}))
