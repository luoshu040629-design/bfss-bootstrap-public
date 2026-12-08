"""Close the visual gap at the current smallest plotted L10plus x2.

This is an explicitly estimated drawing, not a new L10+ optimization result.
No convergence or feasibility is inferred from this closure.
"""
import csv,hashlib,json,math,shutil
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[3]
SOURCE=ROOT/'figure_dependencies/c60c0b2833/figure-provenance.json'
proof=json.loads(SOURCE.read_text())
OUT=Path(__import__('os').environ.get('BFSS_FIGURE_OUTPUT',str(ROOT/'outputs/current-figures')));OUT.mkdir(exist_ok=True)
STEM='BFSS-largeN-level10plus-closed-current-xmin-20261130'

def read_csv(name):
    record=next(x for x in proof['Sources'] if Path(x['Path']).name==name)
    p=next(p for p in (ROOT/'figure_dependencies').rglob(Path(record['Path']).name) if hashlib.sha256(p.read_bytes()).hexdigest()==record['SHA256'])
    with p.open(encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream))

l7=read_csv('latest-level7-results.csv');l8=read_csv('level8plus-audited-grid.csv')
l9=proof['ConnectedLevel9']['Points'];x9=np.array([float(p['X2']) for p in l9]);y9={s:np.array([float(p[s]) for p in l9]) for s in ['Lower','Upper']}
tip=proof['RelaxedTipConnection']['Point'];tx=float(tip['X2']);tk=float(tip['K'])
snap=Path(proof['Level10PlusCandidates']['Source']);assert hashlib.sha256(snap.read_bytes()).hexdigest()==proof['Level10PlusCandidates']['SHA256']
data=json.loads(snap.read_text());points={s:{} for s in ['lower','upper']}
for row in data['Rows']:points[row['Direction']][float(row['X2'])]=float(row['KCandidate'])
for row in proof['Level10PlusLowXCurrent']['Points']:points[row['Direction']][float(row['X2'])]=float(row['K'])
ends={s:min(points[s]) for s in points};assert ends=={'lower':0.3595,'upper':0.3595}
x0=ends['lower'];klo=points['lower'][x0];khi=points['upper'][x0];assert klo<khi

# User correction: connect the existing endpoints directly. No smaller x2
# values and no additional inferred optimization samples are introduced.
closure_x=np.array([x0,x0]);closure_y=np.array([klo,khi])
assert closure_x[0]==closure_x[-1]==x0 and closure_y[0]==klo and closure_y[-1]==khi
assert np.all(closure_x==x0)

plt.rcParams.update({'mathtext.fontset':'cm','font.family':'DejaVu Serif','font.size':11,'axes.unicode_minus':False,'pdf.fonttype':42,'ps.fonttype':42})
xx=np.linspace((9/8)*(2/15)**(2/3),1,1200);arg=np.clip(-9/(64*xx**1.5),-1,1)
y6lo=(8/3)*np.sqrt(xx)*np.cos(np.arccos(arg)/3-2*np.pi/3);y6hi=np.sqrt(8*xx/9)
fig,axes=plt.subplots(1,2,figsize=(12,5.95));fig.subplots_adjust(left=.075,right=.987,bottom=.135,top=.94,wspace=.225)
for ax in axes:
    ax.plot(xx,y6lo,color='#2878b5',lw=1.5,label=r'Analytic $L=6$');ax.plot(xx,y6hi,color='#2878b5',lw=1.5)
    for field in ['LowerK','UpperK']:
        ax.plot([float(p['X2']) for p in l7],[float(p[field]) for p in l7],color='#c83b37',lw=1.35,label=r'$L=7$' if field=='LowerK' else None)
        ys=[float(p[field]) if p[field] and p[field.replace('K','FullAudit')]=='True' else np.nan for p in l8]
        ax.plot([float(p['X2']) for p in l8],ys,color='#238b45',lw=1.8,label=r'$L=8^+$' if field=='LowerK' else None)
    ax.plot(np.r_[x9[::-1],tx,x9],np.r_[y9['Lower'][::-1],tk,y9['Upper']],color='#793b9e',lw=2,label=r'$L=9$',zorder=5)
    lower_x=sorted(points['lower']);upper_x=sorted(points['upper'])
    continuous_x=np.r_[lower_x[::-1],upper_x]
    continuous_y=np.r_[[points['lower'][x] for x in lower_x[::-1]],[points['upper'][x] for x in upper_x]]
    ax.plot(continuous_x,continuous_y,color='#d47b08',lw=1.8,ls='-',marker=None,label=r'$L=10^+$',zorder=7)
    mc=proof['MonteCarlo'];ax.plot(mc['X2Proxy'],mc['KZeroT'],marker='D',markersize=6,ls='none',color='#111111',markeredgecolor='white',markeredgewidth=.6,label=r'$\mathrm{Monte\ Carlo\ extrapolation}$',zorder=8)
    ax.set_xlabel(r'$x_2=\langle\mathrm{tr}\,X_I X_I\rangle/9$',labelpad=8);ax.set_ylabel(r'$K=\langle\mathrm{tr}\,P_I P_I\rangle/18$',labelpad=7);ax.grid(alpha=.18);ax.tick_params(direction='out')
axes[0].set(xlim=(.28,1),ylim=(.1,1),title='Full range');axes[0].legend(loc='upper left',frameon=False,fontsize=9.2,handlelength=2.4,labelspacing=.42)
axes[1].set(xlim=(.325,.425),ylim=(.32,.59),title=r'Low-$x_2$ detail')
for suffix in ['png','pdf']:
    path=OUT/(STEM+'.'+suffix);fig.savefig(path,dpi=240,facecolor='white');shutil.copy2(path,Path('D:/Desktop')/path.name)
plt.close(fig)
record={'SourceFigureProvenance':str(SOURCE),'SourceSHA256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),'ExistingSamplesUnchanged':True,'NewSDPBResults':False,'VisualClosureOnly':True,'ClosureRule':'Direct vertical connector between the existing lower and upper endpoints at x2=0.3595; no smaller x2 locations added.','NewCertifiedBounds':False,'L10plusMinimumClaimed':False,'ClosureLineStyle':'solid','ClosureX2':closure_x.tolist(),'ClosureK':closure_y.tolist(),'PausedPoints':['0.3591','0.3592','0.3593','0.3594'],'Figure':str(OUT/(STEM+'.png')),'PDF':str(OUT/(STEM+'.pdf'))}
(OUT/'figure-provenance.json').write_text(json.dumps(record,indent=2))
print(json.dumps(record))
