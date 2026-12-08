"""Add literature-based thermodynamics to the existing audited energy data.

Run with python-mosek11/Scripts/python.exe. No optimization or input-data edits.
"""
from pathlib import Path
import csv
import hashlib
import json
import shutil

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
SCAN = HERE.parent
DESKTOP = Path('D:/Desktop')
PARAMETERS = dict(a0=7.41, a1=-9.90, a2=5.78, d_adj=2.0, c_adj=0.92)


def curves(t):
    t = np.asarray(t, dtype=float)
    p = PARAMETERS
    leading = p['a0'] * t**(14/5)
    alpha1 = p['a1'] * t**(23/5)
    alpha2 = p['a2'] * t**(29/5)
    nonsinglet = p['d_adj'] * p['c_adj'] * np.exp(-p['c_adj']/t)
    return dict(black_hole_leading=leading, alpha_prime_first=alpha1,
                alpha_prime_second=alpha2, gauged_string_corrected=leading+alpha1+alpha2,
                nonsinglet_excitations=nonsinglet,
                ungauged_prediction=leading+alpha1+alpha2+nonsinglet)


def load_rows(name):
    with (SCAN/name).open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def draw_bounds(ax, rows, mc, objective):
    for ch, color, style in [(51, '#4c78a8', '--'), (139, '#c64b3c', '-')]:
        group = sorted([r for r in rows if int(r['channels']) == ch],
                       key=lambda r: float(r['temperature']))
        t = np.array([float(r['temperature']) for r in group])
        lo = np.array([float(r[objective+'-lower']) for r in group])
        hi = np.array([float(r[objective+'-upper']) for r in group])
        ax.plot(t, lo, style, color=color, lw=1.35, marker='o', ms=2.7,
                label='Level {}, lower'.format({51: 7, 139: 8}[ch]), zorder=3)
        ax.plot(t, hi, style, color=color, lw=1.35, marker='s', ms=2.7,
                label='Level {}, upper'.format({51: 7, 139: 8}[ch]), zorder=3)
        if ch == 139:
            ax.fill_between(t, lo, hi, color=color, alpha=.08, zorder=0)
    ax.plot([float(r['temperature']) for r in mc],
            [float(r[objective]) for r in mc], 'k.', ms=6,
            label='Monte Carlo extrapolation', zorder=6)


def draw_theory(ax):
    t = np.linspace(.5, 1., 501)
    y = curves(t)
    handles = []
    handles += ax.plot(t, y['black_hole_leading'], color='#646464', ls=':', lw=1.8,
                       label=r'Black hole: $7.41T^{14/5}$', zorder=4)
    handles += ax.plot(t, y['gauged_string_corrected'], color='#b67b12', ls='-.', lw=1.9,
                       label=r'Gauged: black hole $+\,\alpha^\prime$ fit', zorder=4)
    within = t <= .8
    beyond = t >= .8
    handles += ax.plot(t[within], y['ungauged_prediction'][within], color='#188254', lw=2.3,
                       label=r'Ungauged: gauged curve $+$ string excitations', zorder=5)
    ax.plot(t[beyond], y['ungauged_prediction'][beyond], color='#188254', lw=2.3,
            ls=(0, (5, 2.3)), zorder=5)
    return handles


def main():
    report = json.loads((HERE/'update-report.json').read_text(encoding='utf-8'))
    for path, digest in report['preserved_inputs'].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
    rows = load_rows('energy-bounds.csv')
    mc = load_rows('monte-carlo-comparison.csv')
    assert len(rows) == 12 and all(int(r['passed_directions']) == 6 for r in rows)
    plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix',
                         'font.size': 11, 'axes.labelsize': 13, 'legend.fontsize': 9.0,
                         'axes.spines.top': False, 'axes.spines.right': False})
    fig, axes = plt.subplots(1, 3, figsize=(14.3, 5.0))
    labels = {'bosonic': r'$\varepsilon_B=(K+V)/(N^2\lambda^{1/3})$',
              'fermion': r'$\varepsilon_F=f/(N^2\lambda^{1/3})$',
              'energy': r'$\varepsilon=E/(N^2\lambda^{1/3})$'}
    for ax, obj in zip(axes, labels):
        draw_bounds(ax, rows, mc, obj)
        ax.set(xlabel=r'$T/\lambda^{1/3}$', ylabel=labels[obj], xlim=(.48, 1.02))
        ax.grid(alpha=.15)
    theory_handles = draw_theory(axes[2])
    shared, shared_labels = axes[0].get_legend_handles_labels()
    fig.subplots_adjust(left=.055, right=.987, bottom=.255, top=.97, wspace=.27)
    fig.legend(shared, shared_labels, loc='lower left', bbox_to_anchor=(.055, .017),
               ncol=3, frameon=False, columnspacing=1.8, handlelength=2.4)
    fig.legend(theory_handles, [h.get_label() for h in theory_handles], loc='lower left',
               bbox_to_anchor=(.684, .009), ncol=1, frameon=False, fontsize=8.6,
               handlelength=2.7, labelspacing=.5)
    stem = 'BFSS-energy-temperature-radius-fit'
    for ext in ['png', 'pdf']:
        path = HERE/f'{stem}.{ext}'
        fig.savefig(path, dpi=220)
        shutil.copy2(path, SCAN/path.name)
        shutil.copy2(path, DESKTOP/path.name)
    plt.close(fig)

    # A larger total-energy view makes the ensemble correction easy to inspect.
    fig, ax = plt.subplots(figsize=(7.4, 6.2))
    draw_bounds(ax, rows, mc, 'energy')
    draw_theory(ax)
    ax.set(xlabel=r'$T/\lambda^{1/3}$', ylabel=labels['energy'], xlim=(.48, 1.02))
    ax.grid(alpha=.15)
    ax.legend(loc='upper left', bbox_to_anchor=(0, -.16), ncol=2, frameon=False, fontsize=9)
    fig.subplots_adjust(left=.10, right=.98, top=.97, bottom=.31)
    for ext in ['png', 'pdf']:
        fig.savefig(HERE/f'BFSS-total-energy-blackhole-strings.{ext}', dpi=220)
    plt.close(fig)

    dense_t = np.linspace(.5, 1., 501)
    dense = curves(dense_t)
    fields = ['temperature', *dense, 'nonsinglet_fit_extrapolation']
    with (HERE/'analytic-energy-curves.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for i, t in enumerate(dense_t):
            w.writerow(dict(temperature=t, **{k: v[i] for k, v in dense.items()},
                            nonsinglet_fit_extrapolation=bool(t > .8)))
    comparison = []
    for r in rows:
        if int(r['channels']) != 139:
            continue
        t = float(r['temperature'])
        y = {k: float(v) for k, v in curves(t).items()}
        value = y['ungauged_prediction']
        matching = next(m for m in mc if abs(float(m['temperature'])-t) < 1e-12)
        lo, hi = float(r['energy-lower']), float(r['energy-upper'])
        comparison.append(dict(temperature=t, **y, mc_energy=float(matching['energy']),
                               lower_139=lo, upper_139=hi, inside_interval=lo <= value <= hi))
    with (HERE/'comparison-at-bootstrap-temperatures.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(comparison[0])); w.writeheader(); w.writerows(comparison)
    assert all(r['inside_interval'] for r in comparison)
    metadata = dict(
        parameters=PARAMETERS, units='T_phys/lambda^(1/3), E/(N^2 lambda^(1/3))',
        large_N=True, finite_N_corrections_included=False,
        a1_a2_source='arXiv:2210.04881v2, equations (3.19) and (5.3), BFSS mu=0 coefficients',
        a1_a2_errors=[.31, .38],
        nonsinglet_source='arXiv:1802.02985v2, equation (22), figure 5',
        c_adj_error=.11, d_adj_is_fit_assumption=True,
        nonsinglet_fit_temperature_range=[.45, .8],
        nonsinglet_theory_source='arXiv:1802.00428',
        uncertainty_band=False,
        reason_no_band='No full joint covariance or truncation-error model is available for the combined literature estimates.',
        curve_status='Low-temperature motivated, MC-calibrated approximation; not an exact analytic prediction or an SDP constraint.',
        no_separate_bosonic_fermionic_theory='The total equation of state alone does not determine the decomposition.',
        dashed_green='Continuation above the T<=0.8 nonsinglet-fit data range.',
        comparison= comparison,
    )
    (HERE/'curve-parameters-and-sources.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
    report.update(plot_generated=True, existing_bound_data_unchanged=True,
                  all_six_combined_curve_values_inside_139_intervals=True)
    (HERE/'update-report.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print(json.dumps(comparison, indent=2))


if __name__ == '__main__':
    main()
