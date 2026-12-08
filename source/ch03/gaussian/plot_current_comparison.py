"""Compare the existing Gaussian extrapolation with the recomputed Level-8 intervals."""
import csv
from pathlib import Path
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__import__('os').environ.get('BFSS_FIGURE_OUTPUT',str(Path(__file__).resolve().parents[3]/'outputs/current-figures'))); ROOT.mkdir(parents=True,exist_ok=True)
DATA = Path(__file__).resolve().parents[3]/'results/ch03/realtime_fit'
GAUSSIAN = Path(__file__).resolve().parents[3]/'results/ch03/gaussian/extrapolated-curves.csv'

with GAUSSIAN.open(encoding='utf-8-sig') as stream:
    rows = list(csv.DictReader(stream))
main = sorted((row for row in rows if row['mode'] == 'native' and row['fit'] == 'main_N7_9_11'), key=lambda row: float(row['time']))
check = sorted((row for row in rows if row['mode'] == 'native' and row['fit'] == 'check_N5_7_9_11'), key=lambda row: float(row['time']))
with (DATA / 'bounds.csv').open() as stream:
    bounds = list(csv.DictReader(stream))
short = [0.] + [j / 50 for j in range(1, 10)]
x2 = 3705721611463 / 9000000000000
t = np.array([float(row['time']) for row in main])
assert np.allclose(t, [float(row['time']) for row in check], atol=0, rtol=0)
plt.rcParams.update({'mathtext.fontset': 'stix', 'font.size': 10,
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), layout='constrained')
for ax, part in zip(axes, ('real', 'imag')):
    selected = sorted((row for row in bounds if row['level'] == '8' and row['component'] == part
                       and float(row['t']) in short), key=lambda row: float(row['t']))
    assert len(selected) == 10
    bt = np.array([float(row['t']) for row in selected])
    offset = -x2 if part == 'real' else bt / 2
    lower = np.array([float(row['lower']) for row in selected]) + offset
    upper = np.array([float(row['upper']) for row in selected]) + offset
    ax.fill_between(bt, lower, upper, color='#dfa03e', alpha=.28,
                    label='Level 8 (node interpolation)')
    values = np.array([float(row[part]) for row in main])
    sensitivity = abs(np.array([float(row[part]) for row in check]) - values)
    envelope = 1.96 * np.array([float(row[part + '_se']) for row in main]) + sensitivity
    shifted = values - values[0] if part == 'real' else values + t / 2
    ax.plot(t, shifted, color='#247a5a', linewidth=1.7, label=r'Gaussian: $N=7,9,11$')
    ax.fill_between(t, shifted - envelope, shifted + envelope, color='#247a5a', alpha=.13)
    ax.set_xlabel(r'$t\,[\lambda^{-1/3}]$')
    ax.set_ylabel(r'$\mathrm{Re}[C(t)-C(0)]$' if part == 'real' else r'$\mathrm{Im}\,C(t)+t/2$')
    ax.set_xlim(0, .2)
    ax.set_xticks(np.arange(0, .201, .05))
    ax.grid(alpha=.2)
    ax.legend(fontsize=8)
fig.suptitle(r'Ungauged BFSS, $T=0.5$: Gaussian evolution versus bootstrap'
             '\n' + r'Large-$N$ extrapolation from $N=7,9,11$')
for suffix in ('.png', '.pdf'):
    path = ROOT / ('BFSS-Gaussian-largerN-comparison-no-radius' + suffix)
    fig.savefig(path, dpi=200)
plt.close(fig)
print('Updated Gaussian comparison figure')
