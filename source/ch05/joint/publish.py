from pathlib import Path
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
import json,csv,copy
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import combined as co

R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/joint'
data=json.loads((R/'verified-results.json').read_text());entries=json.loads((R/'exploration.json').read_text())
rows=[]
for sig in sorted({z['sigma'] for z in data['Results']},key=float):
    row={'sigma':sig}
    for z in data['Results']:
        if z['sigma']==sig:row[z['component']+'_'+z['side']]=z['VerifiedBound']
    rows.append(row)
(R/'total-response-bounds.json').write_text(json.dumps(rows,indent=2))
with (R/'total-response-bounds-full-precision.csv').open('w',newline='',encoding='utf-8-sig') as f:
    w=csv.DictWriter(f,fieldnames=['sigma','P_lower','P_upper','E_lower','E_upper']);w.writeheader();w.writerows(rows)

curve=R/'curve-data.json'
if curve.exists():grid=json.loads(curve.read_text())
else:
    grid=[]
    for sig in np.arange(.1,1.501,.05):
        sf=f'{sig:.3f}';row={'sigma':sf}
        for p,component in [(1,'P'),(2,'E')]:
            for side in ['lower','upper']:
                templates=sorted([z for z in entries if z['p']==p and z['side']==side],key=lambda z:abs(float(z['sigma'])-sig))
                if side=='lower' and sig>=.4:templates=templates[:1]
                errors=[];solved=False
                for source in templates:
                    e=copy.deepcopy(source);e['sigma']=sf
                    e['contacts']=[float(t)*sig/float(source['sigma']) for t in source['contacts']]
                    try:
                        z=co.solve(e);row[component+'_'+side]=z['VerifiedBound'];solved=True;break
                    except (AssertionError,ValueError,ZeroDivisionError) as err:errors.append(str(err))
                if not solved and side=='lower':
                    source=copy.deepcopy(templates[0]);source.update({'alpha':0,'a':1,'b':-1,'c':1,'sigma':sf})
                    for factor in [.95,.99,.999,.8,.5,.1]:
                        source['contacts']=[float(co.M(sf)*co.v.mf(co.v.VL)/co.v.mf(co.v.BU)*factor)]
                        try:
                            z=co.solve(source);row[component+'_'+side]=z['VerifiedBound'];solved=True;break
                        except (AssertionError,ValueError,ZeroDivisionError) as err:errors.append(str(err))
                if not solved:
                    source=copy.deepcopy(templates[0]);source['alpha']=1;source['c']=1;source['sigma']=sf
                    for asign in [-1,1]:
                        for bsign in [-1,1]:
                            source['a']=asign;source['b']=bsign
                            try:
                                z=co.solve(source);row[component+'_'+side]=z['VerifiedBound'];solved=True;break
                            except (AssertionError,ValueError,ZeroDivisionError) as err:errors.append(str(err))
                        if solved:break
                if not solved and side=='upper':
                    iv=co.IV;s=iv.mpf(sf);e=iv.exp(iv.mpf(1));B=co.v.ivf(co.v.BU);V=co.v.ivf(co.v.VU);T=co.v.ivf(co.v.TU)
                    candidates=[V,B/(s*iv.sqrt(2*e)),T/(e*s*s)] if p==1 else [co.v.ivf(co.v.SU),V/(s*iv.sqrt(2*e)),B/(e*s*s),T*(iv.mpf(3)/(2*e))**iv.mpf('1.5')/s**3]
                    row[component+'_'+side]=co.v.decimal_out(min(co.v.hi(t) for t in candidates),True)
                    row[component+'_upper_analytic_maximum_kernel']=True;solved=True
                assert solved,(sf,p,side,errors)
        grid.append(row)
        (R/'curve-data.partial.json').write_text(json.dumps(grid,indent=2))
        print('Verified curve width',sf,flush=True)
    curve.write_text(json.dumps(grid,indent=2))

v=co.v
initial={'sigma':'0','P_lower':str(v.mf(v.VL)),'P_upper':str(v.mf(v.VU)),'E_lower':str(v.mf(v.SL)),'E_upper':str(v.mf(v.SU))}
plotdata=[initial]+grid
plt.rcParams.update({'font.size':10.5,'mathtext.fontset':'stix','axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(2,2,figsize=(11.5,7.1),layout='constrained')
t=np.array([float(z['sigma']) for z in plotdata])
for j,(comp,title) in enumerate([('P',r'$P_{\rm exc}^{(2)}/\mathcal{A}^2$'),('E',r'$\Delta E^{(2)}/\mathcal{A}^2$')]):
    lower=np.array([float(z[comp+'_lower']) for z in plotdata]);upper=np.array([float(z[comp+'_upper']) for z in plotdata])
    assert np.all(lower>0) and np.all(lower<upper)
    for i in [0,1]:
        ax=axes[i,j];mask=t>=.4 if i else np.ones_like(t,dtype=bool)
        x,l,u=t[mask],lower[mask],upper[mask]
        ax.fill_between(x,l,u,color='#31926e',alpha=.21)
        ax.plot(x,u,color='#18684c',lw=1.8,label='Upper bound');ax.plot(x,l,color='#18684c',lw=1.8,label='Lower bound')
        ax.set(xlabel=r'Gaussian width $\sigma_t$',ylabel=title,xlim=(.4 if i else 0,1.5))
        if i:ax.set_yscale('log')
        else:ax.set_ylim(bottom=0)
        ax.grid(alpha=.2)
        panel=['(a) ','(b) ','(c) ','(d) '][2*i+j]
        ax.set_title(panel+('' if i==0 else 'Large-width detail: ')+('Excitation probability' if comp=='P' else 'Deposited energy'))
fig.suptitle(r'$SU(2)$ BFSS complete-current response: joint spectral-moment bounds')
stem='BFSS-SU2-current-joint-response-20261205'
fig.savefig(R/(stem+'.png'),dpi=200)
print('Created complete interval table and figure',flush=True)
