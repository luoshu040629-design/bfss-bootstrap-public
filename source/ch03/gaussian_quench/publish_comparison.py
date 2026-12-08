"""Publish independently simulated equal-time Gaussian radii against SDPB nodes."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
BOOT=Path(r'C:\Users\HUAWEI\Documents\Codex\2026-11-18\bfss-equal-time-eeb-level6-level8\cluster_sdpb_short_quench_radius_level6_7_8_K10.csv')
RMC=3707/9000
A=1.05
COLORS={6:'#C57C27',7:'#256CA6',8:'#BB3543'}


def csv_save(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)


def load():
    data={}
    audits=[]
    for path in sorted(OUT.glob('native-N*-sample*.npz')):
        if not path.with_suffix('.json').exists(): continue
        a=json.loads(path.with_suffix('.json').read_text())
        if not a.get('passed'): continue
        z=np.load(path)
        t=z['time']
        # Raw paired sample variations retain their covariance. Radius-control
        # variate has known expectation and does not alter these variations.
        control=z['control_radius_cv'].copy()
        quench=z['quench_radius_cv'].copy()
        original=np.stack([control.copy(),quench.copy(),control-control[0],quench-quench[0],
                           (quench-quench[0])-(control-control[0])])
        # Exact Gaussian expectation E[V_B]/N^2 = 36*(q+c)^2*(1-1/N^2).
        # Subtract the centered bosonic contribution to r''(0)*t^2/2 as an
        # unbiased control variate. No Af, thermal drift, or bootstrap fitting.
        for label,aa,curve in [('control',1.,control),('quench',A,quench)]:
            vb=a['audits'][label]['initial_energy_parts_per_N2'][1]
            expected_vb=36*(aa*aa*a['parameters']['radius'])**2*(1-1/a['N']**2)
            curve += 4/9*(vb-expected_vb)*t*t
        dc=control-control[0]
        dq=quench-quench[0]
        values=np.concatenate([np.stack([control,quench,dc,dq,dq-dc]),original])
        data.setdefault(a['N'],[]).append(values)
        audits.append(a)
    return t,{n:np.array(v) for n,v in data.items()},audits


def extrapolate(data,sizes):
    xs=np.array([1/n**2 for n in sizes])
    design=np.stack([np.ones(len(xs)),xs],axis=1)
    weights=np.linalg.pinv(design)[0]
    means=np.array([data[n].mean(axis=0)/(1-1/n**2) for n in sizes])
    variances=np.array([data[n].var(axis=0,ddof=1)/len(data[n])/(1-1/n**2)**2 for n in sizes])
    return np.einsum('n,nkt->kt',weights,means),np.sqrt(np.einsum('n,nkt->kt',weights**2,variances)),weights


def plot_bounds(ax,boot,shift=0):
    for level in (6,7,8):
        rows=[r for r in boot if int(r['level'])==level]
        x=np.array([float(r['time_decimal']) for r in rows])
        lo=np.array([float(r['lower']) if r['lower'] else np.nan for r in rows])-shift
        hi=np.array([float(r['upper']) if r['upper'] else np.nan for r in rows])-shift
        ax.fill_between(x,lo,hi,color=COLORS[level],alpha=.08,lw=0)
        for y in (lo,hi):
            ax.plot(x,y,color=COLORS[level],lw=1.6,ls='-' if level==8 else '--',
                    marker={6:'s',7:'o',8:'^'}[level],ms=4,
                    markerfacecolor='white' if level==7 else COLORS[level])


def main():
    t,data,audits=load()
    sizes=sorted(data)
    assert {n:len(v) for n,v in data.items()}=={3:24,5:16,7:12,9:8}, 'Final sample grid is not complete'
    assert all(len(data[n])>=2 for n in sizes)
    primary=[n for n in (5,7,9) if n in data]
    assert len(primary)==3, 'Complete N=5,7,9 before final publication'
    mean,se,weights=extrapolate(data,primary)
    alternative,_,_=extrapolate(data,sizes)
    fit_sensitivity=np.abs(mean-alternative)
    p=json.loads((OUT/'parameters-native.json').read_text())
    boot=list(csv.DictReader(BOOT.open()))
    fields=['control','quench','delta_control','delta_quench','paired_response']
    fields += [name+'_radius_cv_only' for name in fields.copy()]
    rows=[]
    for j,x in enumerate(t):
        row={'time':float(x)}
        for k,field in enumerate(fields):
            row[field]=float(mean[k,j]);row[field+'_statistical_se']=float(se[k,j])
            row[field+'_N_fit_sensitivity']=float(fit_sensitivity[k,j])
        rows.append(row)
    csv_save(ROOT/'gaussian_radius_curves.csv',rows)
    finite=[]
    for n in sizes:
        m=data[n].mean(axis=0);s=data[n].std(axis=0,ddof=1)/np.sqrt(len(data[n]))
        for j,x in enumerate(t):
            row={'N':n,'samples':len(data[n]),'time':float(x)}
            for k,field in enumerate(fields):
                row[field]=float(m[k,j]);row[field+'_statistical_se']=float(s[k,j])
            finite.append(row)
    csv_save(ROOT/'finite_N_radius_curves.csv',finite)
    comparisons=[]
    for b in boot:
        x=float(b['time_decimal']);j=int(np.argmin(np.abs(t-x)))
        assert abs(t[j]-x)<1e-12
        row={'level':b['level'],'time':x,'bootstrap_lower':b['lower'],'bootstrap_upper':b['upper'],
             'gaussian_absolute':mean[1,j],'gaussian_delta':mean[3,j],
             'gaussian_statistical_se':se[1,j],
             'bootstrap_delta_lower':float(b['lower'])-A*A*RMC if b['lower'] else '',
             'bootstrap_delta_upper':float(b['upper'])-A*A*RMC if b['upper'] else ''}
        comparisons.append(row)
    csv_save(ROOT/'bootstrap_node_comparison.csv',comparisons)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,
                         'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(1,2,figsize=(13.6,6.5),dpi=180)
    plot_bounds(axs[0],boot)
    plot_bounds(axs[1],boot,shift=A*A*RMC)
    for ax,k in zip(axs,(1,3)):
        ax.plot(t,mean[k],color='#172B3A',lw=2.5,zorder=6)
        ax.fill_between(t,mean[k]-1.96*se[k],mean[k]+1.96*se[k],color='#172B3A',alpha=.18,lw=0,zorder=5)
        ax.set_xlim(0,.25);ax.set_xlabel('Time t');ax.grid(alpha=.15)
    axs[0].set_title('Absolute radius: initial-state mismatch retained')
    axs[0].set_ylabel(r'$r(t)=\sum_i\langle\mathrm{Tr}\,X_i(t)^2\rangle/(9N)$')
    axs[0].scatter([0],[A*A*RMC],s=45,color=COLORS[8],zorder=8)
    axs[0].annotate(f'MC / bootstrap: {A*A*RMC:.6f}',(0,A*A*RMC),
                    xytext=(.014,.487),arrowprops={'arrowstyle':'-','color':COLORS[8]},fontsize=9)
    axs[0].annotate(f'Gaussian: {A*A*p["radius"]:.6f}',(0,A*A*p['radius']),
                    xytext=(.014,.337),arrowprops={'arrowstyle':'-','color':'#172B3A'},fontsize=9)
    axs[1].set_title('Change from each initial radius (zoom)')
    axs[1].set_ylabel(r'$r(t)-r(0^+)$');axs[1].set_ylim(-.04,.02)
    axs[1].plot(t,mean[2],color='#737B83',ls=':',lw=2)
    axs[1].fill_between(t,mean[2]-1.96*se[2],mean[2]+1.96*se[2],color='#737B83',alpha=.1,lw=0)
    handles=[Line2D([],[],color=COLORS[l],lw=2,label=f'Level {l} SDPB, K=10') for l in (6,7,8)]
    handles += [Line2D([],[],color='#172B3A',lw=2.5,label='Gaussian quench, a=1.05'),
                Line2D([],[],color='#737B83',lw=2,ls=':',label='Gaussian unquenched control')]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.085),ncol=3,frameon=False,fontsize=10)
    fig.suptitle('BFSS equal-time radius | Hanada et al. Gaussian dynamics vs. bootstrap',fontsize=15,y=.98)
    fig.text(.5,.035,'Native Gaussian preparation at T0=0.5; full fermion evolution; large-N estimate from N=5,7,9.\n'
             'Gaussian bands: 1.96 statistical SE only. Different initial states; delta panel compares shapes, not feasibility.\n'
             'SDPB bounds apply at marked nodes; connecting lines guide the eye. Level 7 lower at t=7/32 is unavailable.',
             ha='center',va='center',fontsize=9,color='#444444')
    fig.subplots_adjust(left=.075,right=.98,bottom=.23,top=.87,wspace=.25)
    for suffix in ('png','svg','pdf'):
        fig.savefig(ROOT/f'gaussian_vs_bootstrap_radius.{suffix}',bbox_inches='tight')
    plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(12.8,5.3),dpi=180)
    for k,color,ls,label in [(3,'#172B3A','-','Quenched change'),(2,'#737B83',':','Unquenched change'),
                             (4,'#166D65','--','Paired excess response')]:
        axs[0].plot(t,mean[k],color=color,ls=ls,lw=2,label=label)
        axs[0].fill_between(t,mean[k]-1.96*se[k],mean[k]+1.96*se[k],color=color,alpha=.13,lw=0)
    axs[0].set_title('Background drift and paired response');axs[0].set_ylabel('Radius change')
    axs[0].legend(frameon=False,fontsize=9)
    for n in sizes:
        v=data[n][:,3]/(1-1/n**2)
        axs[1].plot(t,v.mean(axis=0),lw=1.4,label=f'N={n}, {len(v)} samples')
    axs[1].plot(t,mean[3],color='black',lw=2.3,label='N=5,7,9 extrapolation')
    axs[1].plot(t,alternative[3],color='black',lw=1.4,ls='--',label='All sizes extrapolation')
    axs[1].set_title('Finite-N sensitivity');axs[1].set_ylabel(r'$[r_a(t)-r_a(0)]/(1-1/N^2)$')
    axs[1].legend(frameon=False,fontsize=9)
    for ax in axs:
        ax.set_xlabel('Time t');ax.set_xlim(0,.25);ax.grid(alpha=.15)
    fig.text(.5,.015,'Paired response = quenched change minus unquenched change; diagnostic only, not a corrected physical trajectory.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,1))
    fig.savefig(ROOT/'gaussian_controls_and_N_check.png',bbox_inches='tight')
    plt.close(fig)
    maxima={key:max(a['audits'][label][key] for a in audits for label in ('control','quench'))
            for key in ('energy_relative_drift','symplectic_residual','fermion_purity_residual')}
    kinetic=4.5*p['k']; vb=36*p['radius']**2; vf=-p['Af']*np.sqrt(p['c'])
    summary=dict(status='complete',parameters=p,samples={n:len(data[n]) for n in sizes},trajectories=2*sum(map(len,data.values())),
                 Gaussian_EOS_initial_acceleration=dict(control=float(2/9*(2*kinetic-4*vb-vf)),
                    quench=float(2/9*(2*kinetic/A**2-4*vb*A**4-vf*A))),
                 primary_N_fit=primary,primary_weights=weights.tolist(),alternative_N_fit=sizes,
                 initial_radius_gaussian=A*A*p['radius'],initial_radius_bootstrap=A*A*RMC,
                 initial_relative_mismatch=p['radius']/RMC-1,maximum_numerical_residuals=maxima,
                 statistical_controls=['Exactly known Gaussian initial radius.',
                    'Centered initial bosonic potential energy times 4*t^2/9; expectation known analytically; unbiased at every time.',
                    'Raw trajectories and estimates before bosonic control retained. No enforced thermal stationarity.'],
                 endpoint={k:dict(value=float(mean[i,-1]),statistical_se=float(se[i,-1]),
                                  N_fit_sensitivity=float(fit_sensitivity[i,-1])) for i,k in enumerate(fields)},
                 limitations=['Gaussian truncation systematic error not included in bands.',
                              'Native Gaussian EOS is not the MC-constrained thermal state.',
                              'No MC radius calibration or equality scaling applied.',
                              'N extrapolation is a fit diagnostic, not certified convergence.',
                              'Paired background subtraction is a response diagnostic, not a replacement trajectory.'],
                 bootstrap_source=str(BOOT),bootstrap_source_sha256=hashlib.sha256(BOOT.read_bytes()).hexdigest(),
                 sample_sha256={path.name:hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(OUT.glob('native-*.npz'))},
                 program_sha256={path.name:hashlib.sha256(path.read_bytes()).hexdigest() for path in ROOT.glob('*.py')})
    (ROOT/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
