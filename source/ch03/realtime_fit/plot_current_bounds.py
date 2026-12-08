"""Draw the recomputed correlation bounds in the original Figure 3 style."""
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from fractions import Fraction
radius=Fraction(3705721611463,9000000000000)
DATA=Path(__file__).resolve().parents[3]/'results/ch03/realtime_fit/bounds.csv'
root=Path(__import__('os').environ.get('BFSS_FIGURE_OUTPUT',str(Path(__file__).resolve().parents[3]/'outputs/current-figures')))
root.mkdir(parents=True,exist_ok=True)

CUTOFF = 0.8
NAME = 'BFSS-T0p5-level8-vs-level6-tlt0p8'


def load(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def accepted_directions():
    accepted={}
    with DATA.open(encoding='utf-8-sig') as stream:
        for row in csv.DictReader(stream):
            assert Fraction(row['x2_exact'])==radius
            time=float(row['t'])
            if not time:continue
            level=int(row['level']);part=row['component']
            for sign,side in [(1,'lower'),(-1,'upper')]:
                accepted[level,time,part,sign]=float(row[side])
    assert all(sum(key[0]==level for key in accepted)==84 for level in (6,8))
    return accepted


def curve(accepted, level, part, sign):
    initial = float(radius) if part == 'real' else 0.0
    points = [(0.0, initial)] + sorted(
        (time, value) for (ell, time, component, direction), value in accepted.items()
        if ell == level and component == part and direction == sign)
    times, values = np.asarray(points, dtype=float).T
    return times, values


def draw():
    accepted = accepted_directions()
    stamp = datetime.now().astimezone()
    snapshots = root / 'plot-snapshots' / stamp.strftime('%Y%m%d-%H%M%S')
    snapshots.mkdir(parents=True, exist_ok=True)
    fields = ['level', 't', 'component', 'sign', 'bound', 'x2_exact']
    with (snapshots / 'plotted-directions.csv').open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        for (level, time, part, sign), value in sorted(accepted.items()):
            writer.writerow([level, time, part, sign, repr(value), str(radius)])
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharex=True, layout='constrained')
    report = {'GeneratedAt': stamp.isoformat(), 'X2Exact': str(radius),
              'DisplayRange': [0, CUTOFF], 'FigureSizeInches': [12, 4.6],
              'AcceptedDirections': {str(level): sum(key[0] == level for key in accepted) for level in (6, 8)},
              'DataSnapshot': str(snapshots / 'plotted-directions.csv'),
              'UnitScaleChecks': [], 'PlottedTimes': {}}
    for ax, part, formula in zip(axes, ['real', 'imag'],
                                [r'\operatorname{Re}C_{XX}(t)', r'\operatorname{Im}C_{XX}(t)']):
        visible = []
        for level, fill, line, width in [(6, '#93b5dc', '#557aa6', 1),
                                         (8, '#e7aa90', '#be4a26', 1.3)]:
            lower_t, lower = curve(accepted, level, part, 1)
            upper_t, upper = curve(accepted, level, part, -1)
            # Draw the interval where both endpoints have been computed.
            shade_t = np.intersect1d(lower_t, upper_t)
            lo = np.interp(shade_t, lower_t, lower)
            hi = np.interp(shade_t, upper_t, upper)
            assert np.all(lo <= hi + 1e-8), (level, part)
            ax.fill_between(shade_t, lo, hi, color=fill, alpha=.35,
                            label=r'$L=6$' if level == 6 else None)
            for sign, times, values in [(1, lower_t, lower), (-1, upper_t, upper)]:
                paired = np.interp(shade_t, times, values)
                ax.plot(shade_t, paired, color=line, lw=width,
                        label=r'$L=8$' if level == 8 and sign == 1 else None)
                unpaired = ~np.isin(times, shade_t)
                ax.plot(times[unpaired], values[unpaired], linestyle='none',
                        marker='.', markersize=4, color=line)
                visible.extend(values[times < CUTOFF].tolist())
                if times[-1] >= CUTOFF:
                    visible.append(float(np.interp(CUTOFF, times, values)))
                report['PlottedTimes'][f'{level}-{part}-{sign}'] = times[times < CUTOFF].tolist()
        bottom, top = min(visible), max(visible)
        pad = .045 * (top - bottom)
        ax.set(xlabel=r'$t$', ylabel='$' + formula + '$', xlim=(0, CUTOFF),
               ylim=(bottom - pad, top + pad))
        ax.set_xticks(np.arange(0, CUTOFF + .001, .1))
        ax.set_aspect('equal', adjustable='datalim')
        ax.set_autoscaley_on(True)
        ax.grid(alpha=.2)
        ax.legend(loc='lower left' if part == 'real' else 'upper right')
    fig.suptitle(r'Ungauged BFSS: $T=\frac{1}{2}$, $\beta=2$, $x_2='
                 + repr(float(radius)) + '$\n'
                 + r'Original-coordinate PSD violation $<10^{-7}$; $0\leq t<0.8$')
    for _ in range(4):
        fig.canvas.draw()
    fig.set_layout_engine('none')
    fig.canvas.draw()
    for part, ax in zip(['real', 'imag'], axes):
        origin, x_step, y_step = ax.transData.transform([(0, 0), (.1, 0), (0, .1)])
        dx = float(np.linalg.norm(x_step - origin))
        dy = float(np.linalg.norm(y_step - origin))
        assert np.isclose(dx, dy, rtol=1e-12)
        assert np.allclose(ax.get_xlim(), (0, CUTOFF), atol=1e-12, rtol=0)
        report['UnitScaleChecks'].append({'Component': part, 'Ratio': dx / dy,
                                          'YLimits': list(map(float, ax.get_ylim()))})
    for suffix in ('.png', '.pdf'):
        path = root / (NAME + suffix)
        fig.savefig(path, dpi=180)
        shutil.copy2(path, snapshots / path.name)
    plt.close(fig)
    (root / 'plot-current-summary.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    (snapshots / 'plot-summary.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    draw()
