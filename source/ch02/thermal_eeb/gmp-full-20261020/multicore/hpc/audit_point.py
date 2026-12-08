"""Independent 90+ digit replay of saved certificates against all source chunks.

PSD tolerance is checked by Cholesky of M+tol/2 I and its reconstruction
residual. This is an audit only, never a shift in the optimization model.
"""
from pathlib import Path
import argparse, json, time
from fractions import Fraction
import mpmath as mp
import numpy as np
from thermal_model import read, unpack
from objective_spec import OBJECTIVE_ROWS, with_bosonic_row


def audit(data, out, direction, allow_nonoptimal_status=False, complete_diagnostics=False):
    data, out = Path(data), Path(out)
    meta = read(data / 'manifest.json'); info = read(out / 'model-summary.json')
    result = read(out / f'{direction}-solver.json')
    objective = result.get('objective', 'energy')
    objective_row = OBJECTIVE_ROWS[objective]
    report = dict(passed=False, direction=direction, threshold='1e-7', original_source_replay=False,
                  original_source_replay_required=True,
                  all_source_cones=meta['Dimensions'], solver_status=result['solver_status'],
                  objective=objective, objective_row=objective_row)
    report['optimality_rule'] = ('original-primal-dual-certificate' if allow_nonoptimal_status else 'optimal-status-and-original-certificate')
    target = out / f'{direction}-audit.json'
    def finish(**kw):
        report.update(kw); target.write_text(json.dumps(report, indent=2)); print(json.dumps(report), flush=True)
        return report['passed']
    if result['solver_status'] != 'solsta.optimal' and not allow_nonoptimal_status:
        return finish(reason='optimal solver status not attained')
    for name in ('x', 'lambda', 'w'):
        if not (out / f'{direction}-{name}.txt').exists():
            return finish(reason='missing certificate component ' + name)
    texts = [(out / f'{direction}-{name}.txt').read_text().split() for name in ('x', 'lambda', 'w')]
    maxlog = max([0] + [int(mp.log10(abs(mp.mpf(s)))) for values in texts for s in values if mp.mpf(s)])
    mp.mp.dps = max(90, maxlog + 90)
    x, lam, w = [[mp.mpf(s) for s in values] for values in texts]
    n = info['variables']; tol = mp.mpf('1e-7'); sign = 1 if direction == 'lower' else -1
    if len(x) != n or len(lam) != info['equalities'] or len(w) != sum(d*(d+1)//2 for d in info['dimensions']):
        return finish(reason='certificate dimensions mismatch')
    report['original_source_replay'] = True
    def fraction(s):
        q = Fraction(s); return mp.mpf(q.numerator) / q.denominator
    beta = 1 / fraction(info['temperature']); radius = None if info['radius'] is None else fraction(info['radius'])
    mapping = info['coordinate_map']; powers = {int(k): v for k, v in mapping['powers'].items()}
    mixed = {(k, j): col for k, j, col in mapping['mixed']}
    def mapped(k, j):
        if radius is not None:
            return j, radius**k
        if j is None:
            return (None, mp.mpf(1)) if k == 0 else (powers[k], mp.mpf(1))
        return (j if k == 0 else mixed[k, j]), mp.mpf(1)
    quantization = mp.mpf(10) ** (-(meta['ExportDigits'] - 2))
    def chunk(name):
        raw = read(data / name); rows = [dict() for _ in range(raw['rows'])]; b = [mp.mpf(0)] * raw['rows']
        errors = [dict() for _ in rows]; berror = [mp.mpf(0)] * len(rows)
        for kind in ('matrix', 'constant'):
            for term in raw[kind]:
                for pos, val in zip(term['positions'], term['values']):
                    j, fac = mapped(term['radius_power'], pos[1]-1 if kind == 'matrix' else None)
                    v = mp.mpf(str(val).replace('D', 'e').replace('d', 'e')) * fac * beta**term['beta_power']; i = pos[0]-1
                    if j is None:
                        b[i] += v
                        berror[i] += quantization*abs(v)
                    else:
                        rows[i][j] = rows[i].get(j, mp.mpf(0)) + v
                        errors[i][j] = errors[i].get(j,mp.mpf(0)) + quantization*abs(v)
        return rows, b, errors, berror
    def evalrow(row, b):
        return b + mp.fsum(v*x[j] for j, v in row.items())
    orows, oc, oerrors, oberror = chunk('observables.json')
    orows, oc = with_bosonic_row(orows, oc)
    oerrors, oberror = with_bosonic_row(oerrors, oberror)
    value = evalrow(orows[objective_row], oc[objective_row])
    observables = dict(zip(OBJECTIVE_ROWS,
                          (str(evalrow(row, c0)) for row, c0 in zip(orows, oc))))
    stationarity = [mp.mpf(0)] * n
    for j, v in orows[objective_row].items(): stationarity[j] = sign*v
    eqmax = mp.mpf(0); round_eq = mp.mpf(0); round_stat = [mp.mpf(0)] * n
    dual = sign*oc[objective_row]; eqoff = 0
    round_objective = 2*oberror[objective_row]+mp.fsum(v*abs(x[j]) for j,v in oerrors[objective_row].items())
    for j,v in oerrors[objective_row].items():round_stat[j]+=v
    for name in meta['EqualityFiles']:
        rows, b, errors, berror = chunk(name)
        for i, (row, c0) in enumerate(zip(rows, b)):
            mult = lam[eqoff+i]; eqmax = max(eqmax, abs(evalrow(row, c0))); dual -= c0*mult
            round_eq = max(round_eq, berror[i] + mp.fsum(v*abs(x[j]) for j,v in errors[i].items()))
            round_objective += berror[i]*abs(mult)
            for j, v in row.items():
                stationarity[j] -= v*mult; round_stat[j] += errors[i][j]*abs(mult)
        eqoff += len(b)
    psd_reports = []; offset = 0; complement = mp.mpf(0); round_psd = mp.mpf(0); round_complement=mp.mpf(0)
    def cone(rows, center, dim, label, errors=None, berror=None):
        nonlocal offset, dual, complement, round_psd, round_objective, round_complement
        if errors is None:errors=[{j:mp.mpf(0) for j in row} for row in rows]
        if berror is None:berror=[mp.mpf(0)]*len(rows)
        pm = mp.matrix(dim); dm = mp.matrix(dim); at = 0; errnorm = mp.mpf(0)
        for i in range(dim):
            for j in range(i+1):
                row, c0 = rows[at], center[at]; mult = w[offset+at]; v = evalrow(row, c0)
                pm[i,j] = pm[j,i] = v; dm[i,j] = dm[j,i] = mult / (1 if i==j else 2)
                complement += v*mult; dual -= c0*mult
                bound = berror[at] + mp.fsum(a*abs(x[k]) for k,a in errors[at].items())
                errnorm += bound**2 * (1 if i==j else 2)
                round_objective += berror[at]*abs(mult)
                round_complement += bound*abs(mult)
                for k,a in row.items():
                    stationarity[k] -= a*mult; round_stat[k] += errors[at][k]*abs(mult)
                at += 1
        offset += at; round_psd = max(round_psd, mp.sqrt(errnorm)); checks = []
        for mat in (pm, dm):
            try:
                shifted = mat + (tol/2)*mp.eye(dim); factor = mp.cholesky(shifted)
                residual = mp.norm(factor*factor.T - shifted)
                checks.append(dict(passed=bool(residual < tol/2), residual=str(residual)))
            except ValueError:
                checks.append(dict(passed=False, reason='shifted Cholesky failed'))
        psd_reports.append(dict(label=label, dimension=dim, primal=checks[0], dual=checks[1]))
        return all(q['passed'] for q in checks)
    for number, (name, dim) in enumerate(zip(meta['PSDFiles'], meta['Dimensions']), 1):
        (out/f'{direction}-audit-progress.json').write_text(json.dumps(dict(
            block=number,total=len(meta['Dimensions']),dimension=dim,updated=time.strftime('%Y-%m-%d %H:%M:%S'))))
        rows, b, errors, berror = chunk(name)
        if not cone(rows, b, dim, name, errors, berror) and not complete_diagnostics:
            return finish(reason='source PSD audit failed', failed_block=number, psd=psd_reports,
                          equality_max=str(eqmax), objective_candidate=str(value), working_digits=mp.mp.dps)
    if info['energy_positive']:
        if not cone([orows[0]], [oc[0]], 1, 'energy-nonnegative', [oerrors[0]], [oberror[0]]) and not complete_diagnostics:
            return finish(reason='energy positivity audit failed', psd=psd_reports)
    # Replay the outer moment matrices from their stored coordinate definitions.
    if radius is None:
        from thermal_model import Coordinates
        coords = Coordinates(mapping['original'], None); coords.n = mapping['total']
        coords.powers = powers.copy(); coords.mixed = mixed.copy()
        coords.products = {(i,j): col for i,j,col in mapping['products']}
        # The generated largest power is twice the source maximum.
        coords.max_power = max(powers)//2
        for q, (dim, entries) in enumerate(coords.relaxation_cones()):
            if coords.n != mapping['total']:
                return finish(reason='outer moment coordinate replay mismatch')
            rows = [{} if j is None else {j: mp.mpf(1)} for j in entries]
            b = [mp.mpf(j is None) for j in entries]
            if not cone(rows, b, dim, f'radius-outer-{q}'):
                return finish(reason='outer radius PSD audit failed', psd=psd_reports)
    stat = max(map(abs, stationarity), default=mp.mpf(0)); gap = abs(sign*value-dual)
    kkt = abs(sign*value-dual-complement)
    rounding = max(round_eq, round_psd, max(round_stat, default=mp.mpf(0)), round_objective+round_complement)
    primal_cones_pass=all(r['primal']['passed'] for r in psd_reports)
    dual_cones_pass=all(r['dual']['passed'] for r in psd_reports)
    primal_feasible=primal_cones_pass and eqmax+max(round_eq,round_psd)<=tol
    passed = primal_cones_pass and dual_cones_pass and max(eqmax, stat, gap, abs(complement), kkt) + rounding <= tol and rounding <= tol/100
    return finish(passed=bool(passed), objective_primal=str(value), objective_dual=str(dual/sign),
                  **{objective+'_primal':str(value),objective+'_dual':str(dual/sign)},
                  observables_primal=observables,
                  primal_feasible=bool(primal_feasible),primal_cones_pass=primal_cones_pass,dual_cones_pass=dual_cones_pass,
                  equality_max=str(eqmax), stationarity_max=str(stat), absolute_gap=str(gap),
                  complementarity=str(abs(complement)), kkt_identity=str(kkt),
                  export_rounding_budget=str(rounding), working_digits=mp.mp.dps,
                  psd=psd_reports, radius_mode=info['radius_mode'], constraints_replayed=eqoff,
                  cones_replayed=len(psd_reports), accepted_bound=str(dual/sign) if passed else None)


if __name__ == '__main__':
    p=argparse.ArgumentParser();p.add_argument('--data',default=str(Path(__file__).parent/'data'))
    p.add_argument('--output',required=True);p.add_argument('--direction',choices=['lower','upper'],required=True)
    p.add_argument('--allow-nonoptimal-status',action='store_true')
    p.add_argument('--complete-diagnostics',action='store_true')
    a=p.parse_args();raise SystemExit(0 if audit(a.data,a.output,a.direction,a.allow_nonoptimal_status,a.complete_diagnostics) else 3)
