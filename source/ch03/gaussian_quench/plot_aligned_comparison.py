"""Single-panel display with a constant shift of the computed Gaussian radius."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from publish_comparison import BOOT, COLORS, plot_bounds

ROOT = Path(__file__).resolve().parent
STEM = 'gaussian_vs_bootstrap_radius_aligned'


def main():
    source = ROOT/'gaussian_radius_curves.csv'
    with source.open(newline='', encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    with BOOT.open(newline='', encoding='utf-8') as f:
        boot = list(csv.DictReader(f))
    t = np.array([float(r['time']) for r in rows])
    native = np.array([float(r['quench']) for r in rows])
    se = np.array([float(r['quench_statistical_se']) for r in rows])
    zeros = [r for r in boot if abs(float(r['time_decimal'])) < 1e-14]
    assert len(zeros) == 3 and abs(t[0]) < 1e-14
    target = float(zeros[0]['lower'])
    assert all(abs(float(r[k])-target) < 1e-12 for r in zeros for k in ('lower','upper'))
    shift = target-native[0]
    aligned = native+shift
    assert abs(aligned[0]-target) < 1e-14
    assert np.allclose(aligned-aligned[0], native-native[0], atol=1e-14, rtol=0)

    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':11,
                         'axes.spines.top':False, 'axes.spines.right':False})
    fig, ax = plt.subplots(figsize=(8.8,6.8), dpi=190)
    plot_bounds(ax, boot)
    ax.fill_between(t, aligned-1.96*se, aligned+1.96*se,
                    color='#172B3A', alpha=.18, lw=0, zorder=5)
    ax.plot(t, aligned, color='#172B3A', lw=2.5, zorder=6)
    ax.scatter([0], [target], s=40, color='#172B3A', zorder=8, clip_on=False)
    ax.annotate(r'$r(0^+)=0.4541075$', xy=(0,target), xytext=(.014,.507),
                arrowprops={'arrowstyle':'-', 'color':'#172B3A'}, fontsize=10)
    ax.set_xlim(0,.25)
    ax.set_ylim(.285,.78)
    ax.set_xlabel('Time t')
    ax.set_ylabel(r'$r(t)=\sum_i\langle\mathrm{Tr}\,X_i(t)^2\rangle/(9N)$')
    ax.set_title('BFSS equal-time radius | Gaussian dynamics vs. bootstrap', pad=14, fontsize=14)
    ax.grid(alpha=.15)
    handles = [Line2D([],[],color=COLORS[l],lw=1.8,
                      ls='-' if l==8 else '--',marker={6:'s',7:'o',8:'^'}[l],ms=4,
                      markerfacecolor='white' if l==7 else COLORS[l],
                      label=f'Level {l} SDPB, K=10') for l in (6,7,8)]
    handles.append(Line2D([],[],color='#172B3A',lw=2.5,
                          label='Gaussian quench, a=1.05 (shifted)'))
    ax.legend(handles=handles,loc='upper left',frameon=False,fontsize=10)
    fig.text(.5,.045,
             f'Gaussian curve: constant shift +{shift:.8f} to align the initial radius.\n'
             'Display alignment only; Gaussian band = 1.96 statistical SE.\n'
             'SDPB bounds apply at marked nodes; Level 7 lower at t=7/32 is unavailable.',
             ha='center',va='center',fontsize=9,color='#444444',linespacing=1.4)
    fig.subplots_adjust(left=.12,right=.97,top=.90,bottom=.20)
    for suffix in ('png','svg','pdf'):
        fig.savefig(ROOT/f'{STEM}.{suffix}',bbox_inches='tight')
    plt.close(fig)
    with (ROOT/f'{STEM}.csv').open('w',newline='',encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(['time','native_gaussian_radius','vertical_shift','aligned_gaussian_radius','statistical_se'])
        writer.writerows(zip(t,native,np.full_like(t,shift),aligned,se))
    metadata = dict(transformation='r_display(t) = r_native(t) - r_native(0) + r_bootstrap(0)',
                    vertical_shift=float(shift), native_initial_radius=float(native[0]),
                    displayed_initial_radius=float(aligned[0]),
                    displayed_final_radius=float(aligned[-1]),
                    numerical_trajectory_recomputed=False,
                    source_csv_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                    bootstrap_sha256=hashlib.sha256(BOOT.read_bytes()).hexdigest(),
                    figure_files=[f'{STEM}.{s}' for s in ('png','svg','pdf')])
    (ROOT/f'{STEM}.json').write_text(json.dumps(metadata,indent=2))
    print(json.dumps(metadata,indent=2))


if __name__ == '__main__':
    main()
