"""Combine the actual elementary, joint three-moment, and four-moment stages."""
from pathlib import Path
import json,copy,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import combined as co

R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/joint'
OLD=Path(__file__).resolve().parents[3]/'results/ch05/three_moment'
old_entries=json.loads((OLD/'exploration.json').read_text())
grid=json.loads((R/'curve-data.json').read_text())
mp=co.mp;M=co.M;v=co.v;IV=co.IV
V=v.mf(v.VL);VU=v.mf(v.VU);S=v.mf(v.SU);B=v.mf(v.BU)
zstar=mp.findroot(lambda x:mp.exp(x*x)-1-2*x*x,(1,1.3));cstar=(1-mp.exp(-zstar*zstar))/zstar
cache=R/'all-stage-curves.json'
if cache.exists():rows=json.loads(cache.read_text())
else:
    rows=[]
    for current in grid:
        row=copy.deepcopy(current);s=M(row['sigma']);z=s*S/V
        row['elementary_P_lower']=str(V*(1-cstar*z if z<=zstar else mp.exp(-z*z)))
        row['elementary_P_upper']=str(min(VU,B/(s*mp.sqrt(2*mp.e))))
        energy_lower=M(0)
        for aa,bb in [('1','17'),('.5','8.5'),('.025','4.6'),('1e-7','4.18')]:
            a,b=M(aa),M(bb);mass=max(M(0),V-a*B-S/b)
            energy_lower=max(energy_lower,mass*min(a*mp.exp(-s*s*a*a),b*mp.exp(-s*s*b*b)))
        row['elementary_E_lower']=str(energy_lower)
        row['elementary_E_upper']=str(min(S,VU/(s*mp.sqrt(2*mp.e)),B/(mp.e*s*s)))
        for p,comp in [(1,'P'),(2,'E')]:
            for side in ['lower','upper']:
                templates=sorted([e for e in old_entries if e['p']==p and e['side']==side],key=lambda e:abs(float(e['sigma'])-float(s)))
                answer=None
                for source in templates:
                    e=copy.deepcopy(source);e['sigma']=str(s)
                    e['contacts']=[float(x)*float(s)/float(source['sigma']) for x in e['contacts']]
                    try:
                        answer=co.old.solve(e)['VerifiedBound'];break
                    except (AssertionError,ValueError,ZeroDivisionError):pass
                if answer is None:
                    # Globally valid analytic envelopes supplement the narrow
                    # transition where a contact is nearly at infinite frequency.
                    answer=row[f'elementary_{comp}_{side}']
                    row[f'three_{comp}_{side}_analytic_fallback']=True
                row[f'three_{comp}_{side}']=answer
        # Numerical ordering of the nested relaxations; tiny padding differences
        # are far below any displayed precision.
        for comp in ['P','E']:
            assert M(row[f'elementary_{comp}_lower'])<=M(row[f'three_{comp}_lower'])+M('1e-32')
            assert M(row[f'three_{comp}_lower'])<=M(row[f'{comp}_lower'])+M('1e-32')
            assert M(row[f'{comp}_upper'])<=M(row[f'three_{comp}_upper'])+M('1e-32')
            assert M(row[f'three_{comp}_upper'])<=M(row[f'elementary_{comp}_upper'])+M('1e-32')
        rows.append(row)
        print('Compared all stages at',row['sigma'],flush=True)
    cache.write_text(json.dumps(rows,indent=2))

for row in rows:
    # Every earlier certificate also applies to the more constrained stage III.
    # Keep it where it is stronger than an analytic display-grid supplement.
    for comp in ['P','E']:
        row[comp+'_upper']=str(min(M(row[comp+'_upper']),M(row['three_'+comp+'_upper'])))
        row[comp+'_lower']=str(max(M(row[comp+'_lower']),M(row['three_'+comp+'_lower'])))
cache.write_text(json.dumps(rows,indent=2))
fields=['sigma']+[prefix+comp+'_'+side for prefix in ['elementary_','three_',''] for comp in ['P','E'] for side in ['lower','upper']]
with (R/'all-stage-response-curves.csv').open('w',newline='',encoding='utf-8-sig') as f:
    writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)

plt.rcParams.update({'font.size':10.2,'mathtext.fontset':'stix','axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(2,2,figsize=(11.5,7.2))
styles=[('elementary_','#bf823f',.10,'I: elementary moment envelopes'),('three_','#3d76b0',.10,'II: joint three-moment bounds'),('','#157a52',.16,r'III: inverse-square moment added')]
t=np.array([float(z['sigma']) for z in rows])
for j,(comp,title) in enumerate([('P',r'$P_{\rm exc}^{(2)}/\mathcal{A}^2$'),('E',r'$\Delta E^{(2)}/\mathcal{A}^2$')]):
    for i in [0,1]:
        ax=axes[i,j];mask=t>=.4 if i else np.ones_like(t,dtype=bool)
        for prefix,color,opacity,label in styles:
            lower=np.array([float(z[prefix+comp+'_lower']) for z in rows]);upper=np.array([float(z[prefix+comp+'_upper']) for z in rows])
            ax.fill_between(t[mask],lower[mask],upper[mask],color=color,alpha=opacity)
            ax.plot(t[mask],upper[mask],color=color,lw=1.6)
            ax.plot(t[mask],lower[mask],color=color,lw=1.6)
        ax.set(xlabel=r'Gaussian width $\sigma_t$',ylabel=title,xlim=(.4 if i else .1,1.5))
        if i:ax.set_yscale('log')
        else:ax.set_ylim(bottom=0)
        ax.grid(alpha=.18)
        panel=['(a) ','(b) ','(c) ','(d) '][2*i+j]
        ax.set_title(panel+('Large-width detail' if i else ('Excitation probability' if comp=='P' else 'Deposited energy')))
fig.suptitle(r'$SU(2)$ BFSS complete-current response: successive bounds',y=.99,fontsize=15)
fig.legend(handles=[Patch(facecolor=color,edgecolor=color,alpha=.55,label=label) for prefix,color,opacity,label in styles],loc='upper center',bbox_to_anchor=(.5,.95),ncol=3,frameon=False,fontsize=10)
fig.tight_layout(rect=(0,0,1,.90))
name='BFSS-SU2-current-all-stages-20261205.png'
fig.savefig(R/name,dpi=200)
print('Saved all-stage figure',name,flush=True)
