"""Compare old and enlarged-size extrapolations, retaining finite-N data."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import csv
import json
import hashlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from gaussian_bfss import ROOT,X2
from radius_momentum_experiment import OUT as PREVIOUS, KEYS
from extend_large_n import OUT

SIZES=(3,5,7,9,11)
MODES=('native','center_momentum')
FITS={'old_N3_5_7':((3,5,7),1), 'main_N7_9_11':((7,9,11),1),
      'intermediate_N5_7_9':((5,7,9),1),
      'check_N5_7_9_11':((5,7,9,11),1),
      'all_linear':(SIZES,1), 'all_quadratic':(SIZES,2)}
NAMES=('real','imag','equal_time')


def write_csv(name,rows):
    with (OUT/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def load(mode,n):
    directory=OUT if n>7 else (ROOT/'runs' if mode=='native' else PREVIOUS)
    files=sorted(directory.glob(f'{mode}-N{n}-sample[0-9][0-9][0-9].npz'))
    expected={3:12,5:12,7:12,9:8,11:6}[n]
    assert len(files)==expected,(mode,n,len(files),expected)
    arrays=[];audits=[]
    for path in files:
        a=json.loads(path.with_suffix('.json').read_text())
        assert max(a[k] for k in KEYS)<=1e-7
        with np.load(path) as z:
            t=z['time'];r=z['equal_time'].copy()
            if mode=='native' and n<=7:
                r-=(a['boson_second_real']-a['boson_second_expected'])*t*t
            arrays.append(np.array([z['C'].real,z['C'].imag,r])/(1-1/n**2))
        audits.append(a)
    arrays=np.array(arrays)
    return dict(t=t,mean=arrays.mean(axis=0),var=arrays.var(axis=0,ddof=1)/len(arrays),
                samples=len(arrays),audits=audits)


def fit(data,sizes,degree):
    x=1/np.array(sizes,float)**2
    design=np.column_stack([x**j for j in range(degree+1)])
    inverse=np.linalg.pinv(design)
    means=np.array([data[n]['mean'] for n in sizes])
    variances=np.array([data[n]['var'] for n in sizes])
    coefficients=np.einsum('kn,npt->kpt',inverse,means)
    variance=np.einsum('n,npt->pt',inverse[0]**2,variances)
    residuals=means-np.einsum('nk,kpt->npt',design,coefficients)
    chi2=np.sum(residuals**2/np.maximum(variances,1e-30),axis=0)
    return dict(mean=coefficients[0],se=np.sqrt(variance),coefficients=coefficients,
                chi2=chi2,dof=len(sizes)-degree-1,weights=inverse[0])


def main():
    data={m:{n:load(m,n) for n in SIZES} for m in MODES}
    results={m:{name:fit(data[m],*spec) for name,spec in FITS.items()} for m in MODES}
    t=data['native'][3]['t']
    # The fitted-radius endpoints supersede the previous bootstrap slice.
    with (Path(__file__).resolve().parents[3]/'results/ch03/realtime_fit/bounds.csv').open(encoding='utf-8-sig') as f:
        current=[row for row in csv.DictReader(f) if row['level']=='8' and float(row['t'])<0.2]
    bounds=[]
    for time in sorted({float(row['t']) for row in current}):
        row={'time':time}
        for part in ('real','imag'):
            entry=next(r for r in current if float(r['t'])==time and r['component']==part)
            for side in ('lower','upper'):row[part+'_'+side+'_cauchy']=float(entry[side])
        bounds.append(row)
    X2=3705721611463/9000000000000
    rows=[];finite=[];comparisons=[]
    for mode in MODES:
        for n,d in data[mode].items():
            for j,time in enumerate(t):
                row=dict(mode=mode,N=n,samples=d['samples'],time=time)
                for p,name in enumerate(NAMES):
                    row[name]=d['mean'][p,j];row[name+'_se']=np.sqrt(d['var'][p,j])
                finite.append(row)
        for name,r in results[mode].items():
            for j,time in enumerate(t):
                row=dict(mode=mode,fit=name,time=time,dof=r['dof'])
                for p,part in enumerate(NAMES):
                    row[part]=r['mean'][p,j];row[part+'_se']=r['se'][p,j];row[part+'_chi2']=r['chi2'][p,j]
                rows.append(row)
            for b in bounds:
                j=int(round(b['time']/.005))
                comparisons.append(dict(mode=mode,fit=name,**b,
                    real=r['mean'][0,j],real_delta=r['mean'][0,j]-r['mean'][0,0],
                    real_statistical_se=r['se'][0,j],imag=r['mean'][1,j],
                    imag_statistical_se=r['se'][1,j],
                    equal_time_delta=r['mean'][2,j]-r['mean'][2,0]))
    write_csv('finite-N-curves.csv',finite)
    write_csv('extrapolated-curves.csv',rows)
    write_csv('bootstrap-comparison.csv',comparisons)
    plt.rcParams.update({'mathtext.fontset':'stix','font.size':10,
                        'axes.spines.top':False,'axes.spines.right':False})
    colors={'native':'#247a5a','center_momentum':'#176db0'}
    labels={'native':'Original Gaussian ensemble','center_momentum':'Position + momentum adjusted'}
    fig,axmap=plt.subplot_mosaic([['real','imag'],['radius','radius']],
                               figsize=(9,7),layout='constrained')
    axes=[axmap[key] for key in ('real','imag','radius')]
    bt=np.array([b['time'] for b in bounds])
    for i,part in enumerate(('real','imag')):
        offset=-X2 if i==0 else bt/2
        lo=np.array([b[part+'_lower_cauchy'] for b in bounds])+offset
        hi=np.array([b[part+'_upper_cauchy'] for b in bounds])+offset
        axes[i].fill_between(bt,lo,hi,color='#dfa03e',alpha=.28,label='Level 8 (node interpolation)')
    # Manuscript presentation: only the original ensemble's enlarged-N fit.
    for mode in ('native',):
        for name,ls in (('main_N7_9_11','-'),):
            r=results[mode][name]
            sensitivity=np.abs(results[mode]['check_N5_7_9_11']['mean']-r['mean'])
            for p,ax in enumerate(axes):
                offset=t/2 if p==1 else -r['mean'][p,0]
                val=r['mean'][p]+offset
                ax.plot(t,val,color=colors[mode],ls=ls,lw=1.7,
                        label=r'Gaussian: $N=7,9,11$')
                if ls=='-':
                    envelope=1.96*r['se'][p]+sensitivity[p]
                    ax.fill_between(t,val-envelope,val+envelope,color=colors[mode],alpha=.13)
    ylabels=(r'$\mathrm{Re}[C(t)-C(0)]$',r'$\mathrm{Im}\,C(t)+t/2$',r'$\mathcal{R}(t)-\mathcal{R}(0)$')
    for ax,label in zip(axes,ylabels):
        ax.set_xlabel(r'$t\,[\lambda^{-1/3}]$');ax.set_ylabel(label)
        ax.set_xlim(0,.2);ax.set_xticks(np.arange(0,.201,.05))
        ax.grid(alpha=.2);ax.legend(fontsize=8)
    axes[2].axhline(0,color='gray',lw=.7)
    fig.suptitle(r'Ungauged BFSS, $T=0.5$: Gaussian evolution versus bootstrap'
                 '\n'+r'Large-$N$ extrapolation from $N=7,9,11$')
    for ext in ('png','pdf'):
        fig.savefig(OUT/f'BFSS-Gaussian-largerN-comparison.{ext}',dpi=200)
    plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11.8,4.6),layout='constrained')
    j=20;b=next(b for b in bounds if abs(b['time']-.1)<1e-9)
    x=np.linspace(0,1/9,200)
    for mode,ax in zip(MODES,axes):
        init=data[mode][3]['mean'][0,0]
        ax.axhspan(b['real_lower_cauchy']-X2,b['real_upper_cauchy']-X2,color='#dfa03e',alpha=.25,label='Level 8')
        for n in SIZES:
            d=data[mode][n]
            ax.errorbar(1/n**2,d['mean'][0,j]-init,yerr=1.96*np.sqrt(d['var'][0,j]),fmt='o',color=colors[mode],capsize=3)
            offset={11:(-22,18),9:(0,-26),7:(7,12)}.get(n,(5,7))
            ax.annotate(f'$N={n}$',(1/n**2,d['mean'][0,j]-init),xytext=offset,textcoords='offset points',fontsize=8)
        for name,ls,color in (('old_N3_5_7',':','#777777'),('main_N7_9_11','-',colors[mode]),('all_quadratic','--','#a04b80')):
            r=results[mode][name]
            fitx=x[x<=1/min(FITS[name][0])**2]
            values=sum(r['coefficients'][k,0,j]*fitx**k for k in range(len(r['coefficients'])))-init
            fitlabel={'old_N3_5_7':r'Linear: $N=3,5,7$',
                      'main_N7_9_11':r'Linear: $N=7,9,11$',
                      'all_quadratic':'Quadratic: all five sizes'}[name]
            ax.plot(fitx,values,ls=ls,color=color,label=fitlabel)
        ax.set_title(labels[mode]);ax.set_xlabel(r'$1/N^2$')
        ax.set_ylabel(r'$\mathrm{Re}[C(0.1)-C(0)]$');ax.grid(alpha=.2);ax.legend(fontsize=8)
    for ext in ('png','pdf'):
        fig.savefig(OUT/f'BFSS-Gaussian-N-convergence-t0p1.{ext}',dpi=200)
    plt.close(fig)
    audits=[a for m in MODES for n in (9,11) for a in data[m][n]['audits']]
    summary=dict(sizes=SIZES,new_trajectories=len(audits),
        samples_per_mode={n:data['native'][n]['samples'] for n in SIZES},
        primary_fit='linear in 1/N^2 using N=7,9,11 after known SU(N) factor removal',
        primary_fit_sensitivity='difference from N=5,7,9,11 linear fit',
        further_diagnostics='all-five-size linear and quadratic in 1/N^2 fits; see CSV',
        uncertainty='1.96 statistical SE plus fit sensitivity; not a bound on Gaussian or extrapolation truncation error',
        audit_threshold=1e-7,max_audits={k:max(a[k] for a in audits) for k in KEYS},
        maximum_peak_memory_GiB=max(a['peak_working_set_bytes'] for a in audits)/2**30,
        sources={str(ROOT/name):hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                 for name in ('gaussian_bfss.py','extend_large_n.py','publish_larger_n.py')},
        at_t01=[r for r in comparisons if abs(r['time']-.1)<1e-9],
        initial_curvature={},fit_diagnostics_at_t01={},positive_node_screening={})
    for mode in MODES:
        c2=np.array([np.mean([a['Csecond_real_controlled'] for a in data[mode][n]['audits']])/(1-1/n**2) for n in (7,9,11)])
        summary['initial_curvature'][mode]=float(results[mode]['main_N7_9_11']['weights']@c2)
        mainfit=results[mode]['main_N7_9_11']
        oldfit=results[mode]['old_N3_5_7']
        # The old and new fits share N=7 data, so their errors are correlated.
        diffweights=dict.fromkeys(SIZES,0.)
        for n,w in zip((7,9,11),mainfit['weights']):diffweights[n]+=w
        for n,w in zip((3,5,7),oldfit['weights']):diffweights[n]-=w
        difference_se=np.sqrt(sum(diffweights[n]**2*data[mode][n]['var'][:,20] for n in SIZES))
        summary['fit_diagnostics_at_t01'][mode]=dict(
            order=list(NAMES),new_minus_old=(mainfit['mean'][:,20]-oldfit['mean'][:,20]).tolist(),
            shift_statistical_se=difference_se.tolist(),
            main_statistical_se=mainfit['se'][:,20].tolist(),
            main_vs_N5_7_9_11=np.abs(mainfit['mean'][:,20]-results[mode]['check_N5_7_9_11']['mean'][:,20]).tolist(),
            main_vs_quadratic=np.abs(mainfit['mean'][:,20]-results[mode]['all_quadratic']['mean'][:,20]).tolist(),
            fits={name:dict(chi2=r['chi2'][:,20].tolist(),dof=r['dof']) for name,r in results[mode].items()})
        counts=dict(nodes=0,real_shape_center_inside=0,real_absolute_center_inside=0,
                    real_shape_envelope_overlaps=0,imag_center_inside=0,imag_envelope_overlaps=0)
        sensitivity=np.abs(mainfit['mean']-results[mode]['check_N5_7_9_11']['mean'])
        for b in bounds:
            if b['time']<=0:continue
            j=int(round(b['time']/.005));counts['nodes']+=1
            real=mainfit['mean'][0,j];imag=mainfit['mean'][1,j]
            shape=real-mainfit['mean'][0,0]+X2
            er=1.96*mainfit['se'][0,j]+sensitivity[0,j]
            ei=1.96*mainfit['se'][1,j]+sensitivity[1,j]
            counts['real_shape_center_inside']+=int(b['real_lower_cauchy']<=shape<=b['real_upper_cauchy'])
            counts['real_absolute_center_inside']+=int(b['real_lower_cauchy']<=real<=b['real_upper_cauchy'])
            counts['real_shape_envelope_overlaps']+=int(shape+er>=b['real_lower_cauchy'] and shape-er<=b['real_upper_cauchy'])
            counts['imag_center_inside']+=int(b['imag_lower_cauchy']<=imag<=b['imag_upper_cauchy'])
            counts['imag_envelope_overlaps']+=int(imag+ei>=b['imag_lower_cauchy'] and imag-ei<=b['imag_upper_cauchy'])
        summary['positive_node_screening'][mode]=counts
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2))
    report=[
        '# Larger-N Gaussian comparison',
        '',
        'Added N=9 (8 samples per initial ensemble) and N=11 (6 samples). '
        'The previous N=3,5,7 ensembles each contain 12 samples. '
        'Both the original Gaussian EOS ensemble and the adjusted position/momentum ensemble were extended.',
        '',
        'Initial parameters, seeds, normalization, time interval [0,0.2], '
        'output spacing 0.005, integration tolerances and audit threshold 1e-7 are unchanged. '
        'The new computation uses streaming DOP853 observations and an algebraically identical '
        'sparse color contraction. Verification against the original implementation is in streaming-verification.json. '
        'No new bootstrap optimization was performed.',
        '',
        'Primary extrapolation: remove the known SU(N) factor 1-1/N^2 and fit a straight line in 1/N^2 '
        'using N=7,9,11. The fit with N=5,7,9,11 provides the displayed fit sensitivity. '
        'The CSV also includes the original N=3,5,7 fit, the intermediate N=5,7,9 fit, '
        'and linear/quadratic fits using all five sizes. All fits are ordinary least squares; '
        'statistical errors propagate independent finite-N sample-mean variances.',
        '',
        'Shaded Gaussian bands are 1.96 statistical standard errors plus the primary fit sensitivity. '
        'They are diagnostic envelopes, not rigorous error bounds, and exclude Gaussian truncation error. '
        'A quadratic fit is an additional diagnostic, not a proof that the N expansion has converged.',
        '',
        'The curve comparison subtracts the initial real correlator to compare shapes. '
        'The original ensemble still has initial radius 0.3604384931 rather than bootstrap radius 0.3926147171. '
        'Adjusted ensembles are not verified thermal states at T=0.5. '
        'Bootstrap shading connects certified discrete nodes only, up to t=0.18.',
        '',
        '| Ensemble | Fit | Re[C(0.1)-C(0)] | Statistical SE |',
        '|---|---|---:|---:|'
    ]
    for mode in MODES:
        for name,r in results[mode].items():
            report.append(f"| {mode} | {name} | {r['mean'][0,20]-r['mean'][0,0]:.10f} | {r['se'][0,20]:.3g} |")
    b01=next(row for row in bounds if abs(row['time']-.1)<1e-9)
    report.extend(['',
        f"Level8 shape interval at t=0.1: [{b01['real_lower_cauchy']-X2:.10f}, {b01['real_upper_cauchy']-X2:.10f}].",
        '',
        'All new trajectory audits passed. Maximum residuals: '+json.dumps(summary['max_audits'])+'. '
        'These verify numerical integration, not physical accuracy of the Gaussian approximation.',
        '',
        'The changes from the old fit to the primary fit at t=0.1 are smaller than their '
        'statistical errors (including the covariance from shared N=7 samples). '
        'For the primary fit, the original ensemble real-shape envelopes overlap level8 '
        'at all 9 positive nodes, whereas the adjusted real-shape envelopes overlap at none. '
        'The original imaginary-part envelopes overlap at only 3 of 9 nodes. '
        'Thus this calculation does not establish compatibility of the full correlator with bootstrap. '
        'Including a 1/N^4 term does not remove the large real-part discrepancy of the adjusted ensemble.',
        '',
        'Files: BFSS-Gaussian-largerN-comparison.png/pdf; BFSS-Gaussian-N-convergence-t0p1.png/pdf; '
        'finite-N-curves.csv; extrapolated-curves.csv; bootstrap-comparison.csv; summary.json.',
        '',
        'Programs: work/bfss_gaussian_comparison/extend_large_n.py and publish_larger_n.py. '
        'Run extend_large_n.py for each mode with --sizes 9 --samples 8 and --sizes 11 --samples 6, '
        'then run publish_larger_n.py. Existing audited samples are reused. '
        'BFSS_BLAS_THREADS sets BLAS threads for a new runner process (default 1). '
        'The program hashes used for publication are recorded in summary.json.'
    ])
    (OUT/'README.md').write_text('\n'.join(report)+'\n',encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
