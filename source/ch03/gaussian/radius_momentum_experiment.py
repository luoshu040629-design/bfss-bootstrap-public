"""Paired initial-ensemble experiment; does not fit trajectories to bootstrap.

Run each mode, then --publish. All new trajectories are isolated on D:.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from gaussian_bfss import GaussianBFSS, ROOT, X2, AF

OUT = Path('D:/CodexRuns/bfss-gaussian-radius-momentum-20261016')
SIZES = (3, 5, 7)
KEYS = ('energy_relative_drift', 'symplectic_residual', 'fermion_purity_residual')


def parameters(mode):
    p = json.loads((ROOT/'results/center-only-initialization.json').read_text())
    second = -16*p['radius']**2 + AF*np.sqrt(p['c'])/9
    return dict(q=p['q'], c=p['c'], k=p['k'],
                kc=-second-p['k'] if mode == 'center_momentum' else 0.,
                radius=X2, reference_temperature=.5,
                thermal_equilibrium_established=False,
                analytic_Csecond=float(second))


def trajectory(model, p, seed, tight=False):
    opts = dict(rtol=2e-10, atol=2e-12, max_step=.01) if tight else {}
    t, c, r, a, raw = model.simulate(p, seed, **opts)
    # Exact zero-mean controls for independent centered Gaussian momenta.
    slope = a['Cprime_real']
    c_new = c-slope*t
    factor = 1-1/model.N**2
    kinetic_deviation = -a['stationary_Csecond_real']-(p['k']+p['kc'])*factor
    boson_deviation = a['boson_second_real']-a['boson_second_expected']
    r_new = r-2*slope*t-(kinetic_deviation+boson_deviation)*t*t
    assert max(a[k] for k in KEYS) <= 1e-7, a
    return dict(time=t, C=c_new, C_before_momentum_control=c,
                C_uncontrolled=raw, equal_time=r_new,
                equal_time_before_controls=r), a


def run(mode):
    OUT.mkdir(parents=True, exist_ok=True)
    p = parameters(mode)
    (OUT/f'parameters-{mode}.json').write_text(json.dumps(p, indent=2))
    for n in SIZES:
        model = GaussianBFSS(n)
        for sample in range(12):
            dest = OUT/f'{mode}-N{n}-sample{sample:03d}.npz'
            if dest.exists() and dest.with_suffix('.json').exists():
                continue
            values, a = trajectory(model, p, 20261011+n*10000+sample)
            np.savez_compressed(dest, **values)
            dest.with_suffix('.json').write_text(json.dumps(a, indent=2))
            print(json.dumps(dict(mode=mode, N=n, sample=sample+1,
                                  seconds=a['seconds'], audit=max(a[k] for k in KEYS))), flush=True)
    if mode == 'center_momentum':
        values, a = trajectory(GaussianBFSS(5), p, 20261011+50000, tight=True)
        with np.load(OUT/f'{mode}-N5-sample000.npz') as z:
            check = {k:float(np.max(np.abs(values[k]-z[k]))) for k in ('C', 'equal_time')}
        assert max(check.values()) < 1e-7
        (OUT/'step-convergence.json').write_text(json.dumps(dict(differences=check, audit=a), indent=2))


def weights(sizes):
    return np.linalg.pinv(np.column_stack((np.ones(len(sizes)), 1/np.array(sizes, float)**2)))[0]


def collect(mode):
    directory = ROOT/'runs' if mode in ('native', 'matched') else OUT
    means, variances, audits = [], [], []
    for n in SIZES:
        samples = []
        for sample in range(12):
            path = directory/f'{mode}-N{n}-sample{sample:03d}.npz'
            with np.load(path) as z:
                t = z['time']
                r = z['equal_time'].copy()
                a = json.loads(path.with_suffix('.json').read_text())
                if directory != OUT:
                    # Apply the same unbiased equal-time control to old runs.
                    r -= (a['boson_second_real']-a['boson_second_expected'])*t*t
                samples.append(np.array([z['C'].real, z['C'].imag, r])/(1-1/n**2))
            assert max(a[k] for k in KEYS) <= 1e-7
            audits.append(a)
        samples = np.array(samples)
        means.append(samples.mean(axis=0))
        variances.append(samples.var(axis=0, ddof=1)/12)
    means = np.array(means)
    w = weights(SIZES)
    avg = np.einsum('n,npt->pt', w, means)
    se = np.sqrt(np.einsum('n,npt->pt', w*w, variances))
    sensitivity = np.abs(np.einsum('n,npt->pt', weights(SIZES[1:]), means[1:])-avg)
    return t, avg, se, sensitivity, audits


def publish():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    modes = ('native', 'matched', 'center_only', 'center_momentum')
    results = {mode:collect(mode) for mode in modes}
    with Path('D:/CodexRuns/bfss-shared-source-output/earlytime-corrected-20261006/level8-earlytime-bounds.csv').open(encoding='utf-8-sig') as f:
        bounds = [{k:float(row[k]) for k in ('time', 'real_lower_cauchy', 'real_upper_cauchy', 'imag_lower_cauchy', 'imag_upper_cauchy')} for row in csv.DictReader(f)]
    records = []
    comparison = []
    for mode, (t, avg, se, sensitivity, audits) in results.items():
        for j, time in enumerate(t):
            row = dict(mode=mode, time=time)
            for i, name in enumerate(('real', 'imag', 'equal_time')):
                row.update({name:avg[i,j], name+'_se':se[i,j], name+'_fit_sensitivity':sensitivity[i,j]})
            records.append(row)
        for b in bounds:
            j = int(round(b['time']/.005))
            offset = X2-avg[0,0]
            comparison.append(dict(mode=mode, **b, real_shifted_to_bootstrap_radius=avg[0,j]+offset,
                real_delta=avg[0,j]-avg[0,0], imag=avg[1,j],
                real_shape_center_inside=bool(b['real_lower_cauchy']<=avg[0,j]+offset<=b['real_upper_cauchy']),
                equal_time_delta=avg[2,j]-avg[2,0]))
    for name, rows in [('curves.csv',records), ('bootstrap-comparison.csv',comparison)]:
        with (OUT/name).open('w',newline='',encoding='utf-8-sig') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    plt.rcParams.update({'mathtext.fontset':'stix', 'font.size':10, 'axes.spines.top':False, 'axes.spines.right':False})
    fig, axes = plt.subplots(1,2,figsize=(12.6,4.9),layout='constrained')
    bt = np.array([b['time'] for b in bounds])
    blo = np.array([b['real_lower_cauchy'] for b in bounds])-X2
    bhi = np.array([b['real_upper_cauchy'] for b in bounds])-X2
    axes[0].fill_between(bt,blo,bhi,color='#dfa03e',alpha=.26,label='Level 8 (lines interpolate audited nodes)')
    colors = ('#247a5a','#9b3e73','#d35c32','#176db0')
    labels = ('Original Gaussian initial ensemble','Old fixed-radius optimization','Position centers adjusted','Position + momentum centers adjusted')
    for mode, color, label in zip(modes, colors, labels):
        t, avg, se, sens, _ = results[mode]
        for ax, idx in zip(axes, (0,2)):
            val = avg[idx]-avg[idx,0]
            ax.plot(t,val,color=color,label=label,lw=1.7,ls='--' if mode=='center_only' else '-')
            if mode in ('center_only','center_momentum'):
                envelope = 1.96*se[idx]+sens[idx]
                ax.fill_between(t,val-envelope,val+envelope,color=color,alpha=.10)
    axes[1].axhline(0,color='gray',lw=.8)
    axes[0].set_ylabel(r'$\mathrm{Re}[C_{XX}(t)-C_{XX}(0)]$')
    axes[1].set_ylabel(r'$R(t)-R(0),\quad R(t)=\langle\mathrm{Tr}\,X_i(t)^2\rangle/(9N)$')
    for ax in axes:
        ax.set_xlim(0,.2); ax.set_xlabel(r'$t\,[\lambda^{-1/3}]$'); ax.grid(alpha=.2); ax.legend(fontsize=7)
    fig.suptitle('BFSS Gaussian initial-ensemble experiment (large-N extrapolation)\nThermal bootstrap reference: T=0.5; adjusted ensembles are not verified thermal states')
    for ext in ('png','pdf'):
        fig.savefig(OUT/f'BFSS-Gaussian-radius-momentum-comparison.{ext}',dpi=200)
    plt.close(fig)
    audits = [a for mode in ('center_only','center_momentum') for a in results[mode][4]]
    summary = dict(new_trajectories=len(audits), sizes=SIZES, samples_per_size_per_mode=12,
        parameters={m:parameters(m) for m in ('center_only','center_momentum')},
        max_audits={k:max(a[k] for a in audits) for k in KEYS},
        initial_Csecond_momentum_independent=True, thermal_equilibrium_established=False,
        band='1.96 statistical SE plus N5/N7 versus N3/N5/N7 extrapolation sensitivity; excludes physical approximation error',
        controls='Known zero-mean initial radius, slope, bosonic curvature, momentum variance, imaginary cubic controls. Raw arrays retained.',
        comparison_at_t01=[r for r in comparison if abs(r['time']-.1)<1e-9])
    summary['initial_curvatures'] = {}
    for mode in ('center_only', 'center_momentum'):
        p = parameters(mode)
        c2 = []
        for n in SIZES:
            group = [a for a in results[mode][4] if a['N']==n]
            c2.append(np.mean([a['Csecond_real_controlled']/(1-1/n**2) for a in group]))
        value = float(weights(SIZES)@c2)
        summary['initial_curvatures'][mode] = dict(Csecond_extrapolated=value,
            Rsecond_extrapolated=2*(value+p['k']+p['kc']))
    summary['paired_momentum_effect'] = []
    for target in (.1, .2):
        j = int(round(target/.005))
        means, variances = [], []
        for n in SIZES:
            diffs = []
            for sample in range(12):
                with np.load(OUT/f'center_momentum-N{n}-sample{sample:03d}.npz') as a, np.load(OUT/f'center_only-N{n}-sample{sample:03d}.npz') as b:
                    diffs.append(np.array([(a['C'][j]-b['C'][j]).real,
                        (a['C'][j]-b['C'][j]).imag,
                        a['equal_time'][j]-b['equal_time'][j]])/(1-1/n**2))
            diffs = np.array(diffs)
            means.append(diffs.mean(axis=0)); variances.append(diffs.var(axis=0,ddof=1)/12)
        w = weights(SIZES)
        summary['paired_momentum_effect'].append(dict(time=target,
            order=['real', 'imag', 'equal_time'],
            mean=(w@np.array(means)).tolist(),
            standard_error=np.sqrt(w*w@np.array(variances)).tolist()))
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--mode',choices=('center_only','center_momentum'))
    parser.add_argument('--publish',action='store_true')
    args = parser.parse_args()
    if args.publish: publish()
    else: run(args.mode)
