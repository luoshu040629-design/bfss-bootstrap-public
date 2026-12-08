"""Combine the previous radius display and J comparison, showing only L6/L8."""
import csv
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_simpson
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT=Path(__import__('os').environ.get('BFSS_FIGURE_OUTPUT',str(Path(__file__).resolve().parents[3]/'outputs/current-figures'))); ROOT.mkdir(parents=True,exist_ok=True)
WORK=Path(__file__).resolve().parents[3]/'results/ch03/quench'
GAUSS=Path(__file__).resolve().parents[3]/'results/ch03/gaussian_quench'
STEM='BFSS-radius-J-level6-level8-Gaussian'

def read_csv(path):
    with path.open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    radius_source=WORK/'cluster_sdpb_short_quench_radius_level6_7_8_K10.csv'
    radius_gaussian_source=GAUSS/'gaussian_vs_bootstrap_radius_aligned.csv'
    alignment=json.loads((GAUSS/'gaussian_vs_bootstrap_radius_aligned.json').read_text())
    assert digest(radius_source)==alignment['bootstrap_sha256']
    assert digest(GAUSS/'gaussian_radius_curves.csv')==alignment['source_csv_sha256']
    selected_radius=[r for r in read_csv(radius_source) if int(r['level']) in (6,8)]
    assert {int(r['degree']) for r in selected_radius}=={10}
    radius_bounds={}
    for level in (6,8):
        rows=sorted((r for r in selected_radius if int(r['level'])==level),key=lambda r:Fraction(r['time']))
        assert [Fraction(r['time']) for r in rows]==[Fraction(i,32) for i in range(9)]
        assert all(r['lower'] and r['upper'] for r in rows)
        assert all(r[s+'_status']=='numerical audit passed' for r in rows[1:] for s in ('lower','upper'))
        radius_bounds[level]=rows
    radius_gaussian=read_csv(radius_gaussian_source)
    t=np.array([float(r['time']) for r in radius_gaussian])
    native=np.array([float(r['native_gaussian_radius']) for r in radius_gaussian])
    aligned=np.array([float(r['aligned_gaussian_radius']) for r in radius_gaussian])
    radius_se=np.array([float(r['statistical_se']) for r in radius_gaussian])
    shift=alignment['vertical_shift']
    assert np.allclose(aligned-native,shift,rtol=0,atol=1e-14)
    assert all(float(radius_bounds[level][0][s])==float(aligned[0]) for level in (6,8) for s in ('lower','upper'))
    J_source=WORK/'J-level6-level7-level8-K10-with-Gaussian.json'
    J=json.loads(J_source.read_text())
    J_gaussian=J['Gaussian_samples']
    jt=np.array([r['time'] for r in J_gaussian]);jm=np.array([r['J'] for r in J_gaussian]);jse=np.array([r['statistical_se'] for r in J_gaussian])
    assert np.array_equal(t,jt)
    error=float(np.max(np.abs(cumulative_simpson(2*jm,x=t,initial=0)-(aligned-aligned[0]))))
    assert error<1e-7
    J_bounds={level:J['bootstrap']['level'+str(level)]['rows'] for level in (6,8)}
    assert all(len(rows)==9 for rows in J_bounds.values())
    styles={6:dict(color='#39804c',marker='^',ls='--'),8:dict(color='#d14b32',marker='s',ls='-')}
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(1,2,figsize=(12.6,5.7),sharex=True)
    for ax,bounds in zip(axs,(radius_bounds,J_bounds)):
        for level in (6,8):
            rows=bounds[level];x=[float(Fraction(r['time'])) for r in rows]
            lo=[float(r['lower']) for r in rows];hi=[float(r['upper']) for r in rows]
            assert np.all(np.array(lo)<=np.array(hi))
            for y in (lo,hi):ax.plot(x,y,lw=.95,ms=3.3,**styles[level])
            ax.fill_between(x,lo,hi,color=styles[level]['color'],alpha=.055,lw=0)
        ax.set(xlim=(0,.25),xlabel='Time t')
        ax.set_xticks(np.arange(0,.251,.05));ax.grid(alpha=.18,lw=.55);ax.set_axisbelow(True)
    for ax,mean,se in ((axs[0],aligned,radius_se),(axs[1],jm,jse)):
        ax.fill_between(t,mean-1.96*se,mean+1.96*se,color='#202b36',alpha=.15,lw=0,zorder=5)
        ax.plot(t,mean,color='#202b36',lw=1.65,zorder=6)
    axs[0].set(ylabel='r(t)',ylim=(.285,.775))
    axs[0].set_title('(a) Equal-time radius',fontsize=11,pad=12)
    axs[0].annotate(r'$r(0)=0.4541075$',xy=(0,aligned[0]),xytext=(.015,.493),fontsize=8,
                    arrowprops={'arrowstyle':'-','lw':.6,'color':'0.4'})
    axs[1].set(ylabel='J(t)')
    axs[1].set_title(r'(b) Dilation flow $J(t)=\dot r(t)/2$',fontsize=11,pad=12)
    axs[1].axhline(0,color='0.5',lw=.5)
    handles=[Line2D([],[],lw=1.1,ms=4,label='Level %d / %d channels'%(level,{6:29,8:139}[level]),**styles[level]) for level in (6,8)]
    handles.append(Line2D([],[],color='#202b36',lw=1.65,label='Gaussian approximation'))
    fig.suptitle('Squeezed BFSS dynamics: radius and dilation flow',fontsize=15,y=.978)
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,.926),ncol=3,frameon=False,fontsize=10)
    fig.text(.5,.052,
        'Degree-10 SDPB bounds: earlier radius run (left); fixed-initial-moment J run (right).\n'
        f'Gaussian radius shifted by +{shift:.8f} to align r(0); J is unchanged. Gaussian initial moments differ from bootstrap.\n'
        'Gaussian band = 1.96 statistical SE only. Bounds apply at marked times; connecting lines are guides.',
        ha='center',va='center',fontsize=7.5,color='0.38',linespacing=1.5)
    fig.subplots_adjust(left=.067,right=.985,top=.802,bottom=.21,wspace=.235)
    files={suffix:str(ROOT/(STEM+'.'+suffix)) for suffix in ('png','pdf','svg')}
    for suffix,path in files.items():fig.savefig(path,dpi=220)
    plt.close(fig)
    report=dict(levels=[6,8],level7_plotted=False,layout='radius left; dilation flow J right',
        time_test_degree=10,figures=files,existing_numerical_values_unchanged=True,
        radius_bounds={str(k):v for k,v in radius_bounds.items()},J_bounds={str(k):v for k,v in J_bounds.items()},
        Gaussian_radius=radius_gaussian,Gaussian_J=J_gaussian,
        Gaussian_radius_vertical_shift=shift,Gaussian_J_vertical_shift=0,
        Gaussian_initial_moments_equal_to_bootstrap=False,
        bootstrap_panel_provenance='Earlier MC-radius-constrained radius run; J run with fixed initial K,V and exact fourfermion pair.',
        Gaussian_radius_J_integral_identity_max_error=error,
        source_files={str(p):digest(p) for p in (radius_source,radius_gaussian_source,J_source)},
        connecting_lines_are_visual_guides=True)
    data=ROOT/(STEM+'.json');data.write_text(json.dumps(report,indent=2))
    pointer=dict(task='Combined radius and J evolution, level6/8 and Gaussian approximation',levels=[6,8],
                 plot=files['png'],pdf=files['pdf'],svg=files['svg'],data=str(data),status='complete')
    (ROOT/'LATEST_RADIUS_J_LEVEL68_COMPARISON.json').write_text(json.dumps(pointer,indent=2))
    print(json.dumps(dict(**pointer,Gaussian_radius_J_integral_identity_max_error=error)))

if __name__=='__main__':main()
