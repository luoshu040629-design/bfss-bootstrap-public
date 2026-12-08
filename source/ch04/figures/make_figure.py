"""Rebuild the manuscript figure from data; select six archived L10 candidates."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__import__('os').environ.get('BFSS_FIGURE_OUTPUT',str(ROOT/'outputs/current-figures')))
OUT.mkdir(parents=True, exist_ok=True)
SAVED = ROOT
baseline = SAVED / 'figure_dependencies/65dd69a9d5/BFSS-finiteN-N3-N8-closed-thinner-20261124-before-SU3-20261126.json'
csv_source = SAVED / 'figure_dependencies/0d3611f6f3/BFSS-finiteN-four-panel-level8plus-full-audit-20261107-solid-added-20261109.csv'
old_su3_source = SAVED / 'results/ch04/su3-K-audited-boundaries-20261126.json'
mc_source = SAVED / 'figure_dependencies/fe906f2f7b/BFSS-finiteN-N3-N8-added-SU3-146blocks-20261126.json'
history_source = ROOT / 'results/ch04/historical-level10-candidate-inputs.json'
read = lambda p: json.loads(p.read_text(encoding='utf-8-sig'))
old, su3, metadata, history = map(read, [baseline, old_su3_source, mc_source, history_source])
rows = list(csv.DictReader(csv_source.open(encoding='utf-8-sig')))
chosen = {('0.320', 'upper'), ('0.325', 'upper'), ('0.335', 'upper'),
          ('0.550', 'upper'), ('0.330', 'lower'), ('0.375', 'lower')}
points = []
for p in history['Points']:
    if (p['Point'], p['Direction']) not in chosen:
        continue
    last = p['Latest']
    points.append(dict(Point=p['Point'], Direction=p['Direction'],
                       Iteration=last['Iteration'], PrimalK=last['PrimalK'],
                       DualK=last['DualK'], AbsoluteGapK=last['AbsoluteGapK'],
                       MidpointDrift20=p['Window20']['DeltaMid'],
                       SignedMinimizationPDK=last['SignedMinimizationPDK'],
                       Source=p['Sources'], CandidateOnly=True,
                       OriginalCoordinateAuditPassed=False))
points.sort(key=lambda p: (p['Direction'] != 'upper', float(p['Point'])))
assert len(points) == 6
assert not any(p['Point'] == '0.550' and p['Direction'] == 'lower' for p in points)

plt.rcParams.update({'font.family': 'DejaVu Serif', 'mathtext.fontset': 'stix',
                     'font.size': 12, 'axes.unicode_minus': False, 'svg.fonttype': 'none'})
fig, axes = plt.subplots(1, 2, figsize=(14, 6.7), sharey=True)
fig.subplots_adjust(left=.07, right=.985, bottom=.26, top=.86, wspace=.16)
colors = {'6': '#24749b', '7': '#c9562b', '8+': '#087c59', 'complete': '#8b3284'}
reference = {}

def reference_line(ax, n, level, direction, values, width):
    line, = ax.plot(*zip(*values), color=colors[level], lw=width, zorder=2)
    actual = [[float(x), float(y)] for x, y in zip(line.get_xdata(), line.get_ydata())]
    assert actual == [[float(x), float(y)] for x, y in values]
    reference[f'{n}:{level}:{direction}'] = actual

for ax, n in zip(axes, (3, 8)):
    for level in ('6', '7'):
        for side in ('min', 'max'):
            vals = sorted((float(r['X2']), float(r['K'])) for r in rows
                          if int(float(r['N'])) == n and r['Level'] == level and r['Direction'] == side)
            reference_line(ax, n, level, side, vals, 1.8 * old['line_width_scale'])
    for side, field in [('lower', 'lower_points'), ('upper', 'upper_points')]:
        vals = sorted((float(x), float(y)) for x, y in old[field][str(n)].items())
        reference_line(ax, n, '8+', side, vals, 1.9 * old['line_width_scale'])
    for e in old.get('plot_only_tip_extensions', []):
        if e['N'] == n:
            ax.plot(*zip(*e['path']), color=colors[e['level']], lw=1.8 * old['line_width_scale'])
    if n == 3:
        for side in ('lower', 'upper'):
            vals = sorted((float(p['FixedX2']), float(p['KBoundary'])) for p in su3['Entries'] if p['Direction'] == side)
            assert len(vals) == 13
            reference_line(ax, n, 'complete', side, vals, 1.55)
    ax.set(xlim=(.26, .82), ylim=(.07, .90), xlabel=r'$x_2=\langle\mathrm{tr}\,X_I X_I\rangle/9$')
    ax.set_title(rf'$SU({n})$', loc='left', fontsize=20, pad=12)
    ax.grid(color='#dce0e3', lw=.65)
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(labelsize=12)
axes[0].set_ylabel(r'$K=\langle\mathrm{tr}\,P_I P_I\rangle/18$', fontsize=15)

def candidate(ax, p, size=6.7):
    upper = p['Direction'] == 'upper'
    ax.plot(float(p['Point']), p['DualK'], marker='^' if upper else 'v',
            ms=size, mec='#20364d' if upper else '#be3b43', mfc='white',
            mew=1.3, ls='none', zorder=10)

for p in points:
    candidate(axes[0], p)

# The old N=8 star is retained exactly; the SU(3) star is omitted entirely.
mc8 = metadata['MCPointsUnchanged']['8']
axes[1].plot(*mc8, marker='*', color='#263238', ms=13, ls='none', zorder=8)
assert len([l for l in axes[0].lines if l.get_marker() == '*']) == 0
assert len([l for l in axes[1].lines if l.get_marker() == '*']) == 1

# A small inset separates the three nearby upper candidates.
zoom = axes[0].inset_axes([.49, .245, .47, .30])
for key, vals in reference.items():
    n, level, direction = key.split(':')
    if n == '3':
        zoom.plot(*zip(*vals), color=colors[level], lw=.9)
for p in points:
    if float(p['Point']) <= .375:
        candidate(zoom, p, 5.2)
zoom.set(xlim=(.313, .383), ylim=(.317, .480))
zoom.set_xticks([.32, .35, .375])
zoom.tick_params(labelsize=8, pad=2)
zoom.grid(color='#e5e7eb', lw=.5)
zoom.set_title('Level 10 complete: detail', fontsize=8.5, pad=4)

fig.suptitle('BFSS: finite-$N$ bootstrap comparison', fontsize=21, y=.97)
handles = [Line2D([], [], color=colors[k], lw=1.7, label=s) for k, s in
           [('6', r'$m=1$ Level 6'), ('7', r'$m=1$ Level 7'), ('8+', r'$m=1$ Level $8^+$'),
            ('complete', r'Level $8^+$ complete')]]
handles.extend([Line2D([], [], marker='^', mfc='white', mec='#20364d', mew=1.3,
                       color='#20364d', ls='none', label='Level 10 complete (upper)'),
                Line2D([], [], marker='v', mfc='white', mec='#be3b43', mew=1.3,
                       color='#be3b43', ls='none', label='Level 10 complete (lower)'),
                Line2D([], [], marker='*', color='#263238', ls='none', ms=10,
                       label='SU(8) MC extrapolation proxy')])
fig.legend(handles=handles[:4], loc='lower center', bbox_to_anchor=(.52, .135),
           ncol=4, frameon=False, fontsize=11)
fig.legend(handles=handles[4:], loc='lower center', bbox_to_anchor=(.52, .080),
           ncol=3, frameon=False, fontsize=10.5)
stem = OUT / 'BFSS-finiteN-SU3-level10-candidates-SU8-MC-20261204-v2'
fig.savefig(stem.with_suffix('.png'), dpi=240, facecolor='white')
fig.savefig(stem.with_suffix('.svg'), facecolor='white')
plt.close(fig)
manifest = dict(Figure=stem.with_suffix('.png').name, Candidates=points,
                CandidateValueField='Physical dual objective K (sign-converted from each optimization)',
                ErrorBars=False, CandidateConnectingLines=False,
                GreyFooterRemoved=True,
                LegendLabels=[r'm=1 Level 6',r'm=1 Level 7',r'm=1 Level 8+',r'Level 8+ complete',
                              'Level 10 complete (upper)','Level 10 complete (lower)',
                              'SU(8) MC extrapolation proxy'],
                SU3MonteCarloMarkers=0, SU8MonteCarloMarker=mc8,
                SU8MCInterpretation='Inherited extrapolation proxy, not a direct SU(8) ground-state measurement',
                ReferenceCurveData=reference, PlotOnlyTipExtensions=old.get('plot_only_tip_extensions', []),
                AllReferenceCurveCoordinatesPreserved=True,
                Sources=[dict(Path=str(p), SHA256=hashlib.sha256(p.read_bytes()).hexdigest())
                         for p in [baseline, csv_source, old_su3_source, mc_source, history_source]],
                PNG_SHA256=hashlib.sha256(stem.with_suffix('.png').read_bytes()).hexdigest())
(OUT / 'figure-provenance.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
with (OUT / 'SU3-level10-candidates.csv').open('w', newline='', encoding='utf-8-sig') as f:
    fields = ['Point', 'Direction', 'Iteration', 'PrimalK', 'DualK', 'AbsoluteGapK', 'MidpointDrift20', 'CandidateOnly']
    w = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore'); w.writeheader(); w.writerows(points)
print(json.dumps(dict(Figure=str(stem.with_suffix('.png')), Candidates=len(points),
                      ReferenceSeries=len(reference), SU3MC=0, SU8MC=1)))
