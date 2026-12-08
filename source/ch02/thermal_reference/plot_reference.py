"""Add the analytic planar alpha'^3 reference while preserving all bootstrap data."""
from pathlib import Path
import importlib.util,json,csv,hashlib,shutil
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R=Path(__import__('os').environ.get('BFSS_FIGURE_OUTPUT',str(Path(__file__).resolve().parents[3]/'outputs/current-figures'))); R.mkdir(parents=True,exist_ok=True)
OLD=Path(__file__).resolve().parents[1]/'thermal_eeb/temperature-scan-20261025/blackhole-string-comparison-20261027'
SCAN=Path(__file__).resolve().parents[3]/'results/ch02/thermal_scan'
spec=importlib.util.spec_from_file_location('previous_plot',OLD/'plot_blackhole_strings.py')
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old); old.SCAN=SCAN
mp.mp.dps=80;M=mp.mpf
a0=2**(M(21)/5)*3**(M(12)/5)*5**(M(2)/5)*mp.pi**(M(14)/5)/7**(M(19)/5)
a1=-M(1728701)/11*3**(M(14)/5)*mp.pi**(M(8)/5)*mp.zeta(3)/(2**(M(38)/5)*5**(M(1)/5)*7**(M(23)/5))
inputs=[SCAN/'energy-bounds.csv',SCAN/'monte-carlo-comparison.csv',SCAN/'radius-fit-grid.csv']
hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
rows=old.load_rows('energy-bounds.csv');mc=old.load_rows('monte-carlo-comparison.csv')
assert len(rows)==12 and all(int(row['passed_directions'])==6 for row in rows)

plt.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','font.size':12,
                     'axes.labelsize':14,'legend.fontsize':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,3,figsize=(14.3,5.25))
labels={'bosonic':r'$\varepsilon_B=(K+V)/(N^2\lambda^{1/3})$',
        'fermion':r'$\varepsilon_F=f/(N^2\lambda^{1/3})$',
        'energy':r'$\varepsilon=E/(N^2\lambda^{1/3})$'}
for ax,obj in zip(axes,labels):
    old.draw_bounds(ax,rows,mc,obj)
    ax.set(xlabel=r'$T/\lambda^{1/3}$',ylabel=labels[obj],xlim=(.08 if obj=='energy' else .48,1.02))
    ax.grid(alpha=.15)

# Retain the old MC-calibrated models on their original temperature range.
t=np.linspace(.1,1,901);curves=old.curves(t)
ax=axes[2]
h0,=ax.plot(t,curves['black_hole_leading'],color='#646464',ls=':',lw=1.8,zorder=4,label=r'Black hole: $7.41T^{14/5}$')
h1,=ax.plot(t,curves['gauged_string_corrected'],color='#b67b12',ls='-.',lw=1.9,zorder=4,label='Gauged: MC fit')
within=(t>=.5)&(t<=.8);beyond=t>=.8
h2,=ax.plot(t[within],curves['ungauged_prediction'][within],color='#188254',lw=2.2,zorder=5,label='Ungauged: MC-based gap model')
ax.plot(t[beyond],curves['ungauged_prediction'][beyond],color='#188254',lw=2.2,ls=(0,(5,2.3)),zorder=5)

# Add the low-temperature line directly to the third, total-energy panel.
# Its temperature axis is extended; the existing bootstrap sample stays fixed.
low=np.linspace(.1,.5,401)
leading=float(a0)*low**(14/5);nlo=leading+float(a1)*low**(23/5)
prior=old.curves(low)['gauged_string_corrected']
h3,=ax.plot(low,nlo,color='#8951a4',ls='-',lw=2.5,label=r'Gauged analytic $\alpha^{\prime3}$ (low $T$)',zorder=7)
ax.set_xticks([.1,.3,.5,.7,.9,1.0])

shared,names=axes[0].get_legend_handles_labels()
fig.subplots_adjust(left=.055,right=.987,bottom=.285,top=.97,wspace=.27)
fig.legend(shared,names,loc='lower left',bbox_to_anchor=(.055,.035),ncol=3,frameon=False,fontsize=9.7,handlelength=2.3,columnspacing=1.6)
fig.legend(handles=[h0,h1,h2,h3],loc='lower left',bbox_to_anchor=(.684,.008),ncol=1,frameon=False,fontsize=9.2,handlelength=2.7,labelspacing=.45)
stem='BFSS-energy-temperature-SUGRA-20261205'
fig.savefig(R/(stem+'.png'),dpi=220)
fig.savefig(R/(stem+'.pdf'))
plt.close(fig)

with (R/'new-low-temperature-reference.csv').open('w',newline='',encoding='utf-8-sig') as f:
    out=csv.writer(f);out.writerow(['T','Leading_exact_a0','Gauged_old_MC_parametrization','Gauged_new_analytic_NLO','Relative_NLO_correction_to_leading'])
    for x,lo,previous,n in zip(low,leading,prior,nlo):out.writerow([x,lo,previous,n,float(abs(a1)/a0)*x**(9/5)])
assert np.all(nlo>0)
for p in inputs:assert hashlib.sha256(p.read_bytes()).hexdigest()==hashes[str(p)]
metadata={'a0':str(a0),'a1':str(a1),'Source':'https://arxiv.org/abs/2611.25022v1','SourceEquation':'4.9',
          'CorrectionOrder':'planar tree-level alpha-prime cubed','NextPowerInEnergy':'T^(29/5)',
          'NewReferenceTemperatureRange':[.1,.5],'OriginalBootstrapRange':[.5,1.0],
          'OriginalInputSHA256':hashes,'AllBootstrapInputFilesUnchanged':True,
          'OriginalMCModelParameters':old.PARAMETERS,'OldMCCurvesRecalibrated':False,
          'NewNLOZeroTemperature':str((a0/abs(a1))**(M(5)/9)),
          'EndpointNewEnergy':str(a0*M('.5')**(M(14)/5)+a1*M('.5')**(M(23)/5))}
(R/'reference-metadata.json').write_text(json.dumps(metadata,indent=2))
print('Created reference plot; all original bootstrap and MC input hashes preserved.',flush=True)
