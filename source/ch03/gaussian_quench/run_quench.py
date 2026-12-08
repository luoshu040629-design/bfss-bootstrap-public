"""Full boson-covariance / Majorana-covariance Gaussian BFSS squeeze experiment.

Evolve the equal-time equations (9),(13) of arXiv:1810.03378. No unequal-time
extension, no radius fit, no dynamical closure beyond the paper's Gaussian one.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
import argparse
import gc
import hashlib
import json
import time
from pathlib import Path
import numpy as np
from scipy.integrate import DOP853
from scipy.linalg import eigh
from gaussian_core import GaussianBFSS, thermal_parameters, D

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results'
TIMES = np.linspace(0., .25, 81)
AUDIT_TOL = 1e-7


def save_json(path, data):
    tmp = path.with_suffix(f'.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(data, indent=2), encoding='utf-8')
    tmp.replace(path)


def initial_state(model, params, seed):
    rng = np.random.default_rng(seed)
    n = model.n
    mu = rng.normal(size=n) * np.sqrt(params['c'])
    pi = rng.normal(size=n) * np.sqrt(params['kc'])
    L = model.fermion_L(mu)
    vals, vec = eigh(1j * L, check_finite=False, driver='evd')
    pos = vec[:, vals > 0]
    B = (pos @ pos.conj().T).imag
    return np.concatenate((mu, pi, np.eye(n).ravel(), np.zeros(n*n),
                           np.zeros(n*n), np.eye(n).ravel(), B.ravel()))


def energy_parts(model, y, p):
    mu, pi, U, V, W, Z, B = model.unpack(y)
    kinetic = .5 * (pi @ pi + p['q'] * np.sum(W*W) + p['k'] * np.sum(Z*Z))
    yukawa = -.5 * np.sum(model.fermion_L(mu) * B)
    total = model.energy(y, p)
    return np.array([kinetic, total-kinetic-yukawa, yukawa])


def squeezed(model, reference_y, p, a):
    q = dict(p)
    q.update(q=p['q']*a*a, c=p['c']*a*a,
             k=p['k']/(a*a), kc=p['kc']/(a*a), radius=p['radius']*a*a)
    y = reference_y.copy()
    y[:model.n] *= a
    y[model.n:2*model.n] /= a
    # Fermion state is unchanged; q and k carry the quantum squeeze while
    # U=Z=I are the propagator measured from the post-quench initial time.
    return y, q


def observe(model, y, p):
    mu, pi, U, V, W, Z, B = model.unpack(y)
    norm = D*model.N**2
    center = mu @ mu / norm
    quantum = (p['q']*np.sum(U*U) + p['k']*np.sum(V*V))/norm
    slope = 2*(mu@pi + p['q']*np.sum(U*W) + p['k']*np.sum(V*Z))/norm
    return np.array([center+quantum, center, quantum, slope])


def integrate(model, y0, p, tight=False, max_step=.04):
    start = time.perf_counter()
    solver = DOP853(lambda t,y: model.rhs(t,y,p), 0., y0, .25,
                    rtol=2e-11 if tight else 2e-9,
                    atol=2e-13 if tight else 2e-11,
                    max_step=.01 if tight else max_step)
    obs = [observe(model,y0,p)]
    e0 = model.energy(y0,p)
    energy_drift = 0.
    index = 1
    while solver.status == 'running':
        message = solver.step()
        assert solver.status != 'failed', message
        energy_drift = max(energy_drift, abs(model.energy(solver.y,p)-e0)/max(1,abs(e0)))
        if index<len(TIMES) and TIMES[index]<=solver.t:
            dense = solver.dense_output()
            while index<len(TIMES) and TIMES[index]<=solver.t:
                obs.append(observe(model,dense(TIMES[index]),p))
                index += 1
            del dense
    assert index == len(TIMES)
    mu,pi,U,V,W,Z,B = model.unpack(solver.y)
    n = model.n
    symp = max(np.max(np.abs(U.T@Z-W.T@V-np.eye(n))),
                np.max(np.abs(U.T@W-W.T@U)), np.max(np.abs(V.T@Z-Z.T@V)))
    purity = np.max(np.abs(B@B+.25*np.eye(model.nf)))
    initial = energy_parts(model,y0,p)/model.N**2
    curvature = 2/9*(2*initial[0]-4*initial[1]-initial[2])
    audit = dict(seconds=time.perf_counter()-start, nfev=solver.nfev,
                 max_step=.01 if tight else max_step,
                 energy_relative_drift=float(energy_drift), symplectic_residual=float(symp),
                 fermion_purity_residual=float(purity),
                 initial_energy_parts_per_N2=initial.tolist(), initial_acceleration=float(curvature),
                 **model.checks)
    audit['passed'] = bool(max(energy_drift,symp,purity) < AUDIT_TOL)
    assert audit['passed'], audit
    del solver
    gc.collect()
    return np.array(obs), audit


def verify():
    OUT.mkdir(exist_ok=True)
    p = thermal_parameters()
    model = GaussianBFSS(2, sparse_color_map=True)
    y = initial_state(model,p,20261124)
    mu,pi,U,V,W,Z,B = model.unpack(y)
    dy = model.rhs(0,y,p)
    force = dy[model.n:2*model.n]
    direction = np.random.default_rng(42).normal(size=model.n)
    direction /= np.linalg.norm(direction)
    step = 1e-5
    yp,ym = y.copy(), y.copy()
    yp[:model.n] += step*direction
    ym[:model.n] -= step*direction
    numerical = (model.energy(yp,p)-model.energy(ym,p))/(2*step)
    gradient_error = abs(numerical+force@direction)
    ys,ps = squeezed(model,y,p,1.05)
    energies = energy_parts(model,y,p)
    predicted = energies @ np.array([1.05**-2,1.05**4,1.05])
    scale_error = abs(model.energy(ys,ps)-predicted)
    standard,audit = integrate(model,ys,ps)
    tighter,tight_audit = integrate(model,ys,ps,tight=True)
    integration_error = np.max(np.abs(standard-tighter))
    checks = dict(force_energy_directional_derivative_error=float(gradient_error),
                  squeeze_energy_scaling_error=float(scale_error),
                  standard_vs_tight_observable_error=float(integration_error),
                  algebra=model.checks, standard=audit, tight=tight_audit,
                  qk=p['q']*p['k'])
    assert gradient_error<1e-7 and scale_error<1e-10 and integration_error<1e-7
    save_json(OUT/'implementation_checks.json',checks)
    print(json.dumps(checks),flush=True)


def run(N,samples,mode,start_sample=0,max_step=.04):
    OUT.mkdir(exist_ok=True)
    p = thermal_parameters(None if mode=='native' else 3707/9000)
    save_json(OUT/f'parameters-{mode}.json',p)
    model = GaussianBFSS(N,sparse_color_map=True)
    for sample in range(start_sample,samples):
        dest = OUT/f'{mode}-N{N}-sample{sample:03d}.npz'
        if dest.exists() and dest.with_suffix('.json').exists():
            prior = json.loads(dest.with_suffix('.json').read_text())
            if prior.get('passed'): continue
        seed = 20261124+10000*N+sample
        y = initial_state(model,p,seed)
        arrays = dict(time=TIMES)
        audits = {}
        for label,a in [('control',1.),('quench',1.05)]:
            ys,ps = squeezed(model,y,p,a)
            obs,audit = integrate(model,ys,ps,max_step=max_step)
            arrays[label+'_raw'] = obs
            expected0 = (1-1/N**2)*ps['radius']
            # Only the exactly known ensemble mean of r(0) is a control variate.
            # This does not enforce thermal stationarity or fit bootstrap data.
            arrays[label+'_radius_cv'] = obs[:,0]-obs[0,0]+expected0
            audits[label] = audit
        with dest.with_suffix('.tmp').open('wb') as f:
            np.savez_compressed(f,**arrays)
        dest.with_suffix('.tmp').replace(dest)
        record = dict(N=N,sample=sample,seed=seed,mode=mode,parameters=p,
                      audits=audits,passed=all(x['passed'] for x in audits.values()),
                      core_sha256=hashlib.sha256((ROOT/'gaussian_core.py').read_bytes()).hexdigest())
        save_json(dest.with_suffix('.json'),record)
        print(json.dumps(dict(N=N,sample=sample+1,samples=samples,mode=mode,
                    seconds=sum(a['seconds'] for a in audits.values()),
                    endpoint_control=float(arrays['control_radius_cv'][-1]),
                    endpoint_quench=float(arrays['quench_radius_cv'][-1]))),flush=True)
        del y
        gc.collect()


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--N',type=int,default=3)
    ap.add_argument('--samples',type=int,default=12)
    ap.add_argument('--mode',choices=['native','mc_constrained'],default='native')
    ap.add_argument('--start',type=int,default=0)
    ap.add_argument('--max-step',type=float,default=.04)
    ap.add_argument('--verify',action='store_true')
    args=ap.parse_args()
    if args.verify: verify()
    else: run(args.N,args.samples,args.mode,args.start,args.max_step)
