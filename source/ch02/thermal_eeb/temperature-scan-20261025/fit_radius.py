"""Empirical interpolation of the ungauged large-N continuum radius, Table 2."""
from pathlib import Path
from fractions import Fraction
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
rows=list(csv.DictReader((HERE.parent/'literature-ungauged-radius.csv').open()))
t=np.array([float(r['temperature']) for r in rows]);y=np.array([float(r['R2']) for r in rows]);s=np.array([float(r['error_R2']) for r in rows])
fits={}
for degree in (1,2):
    X=np.vander(t-.75,degree+1,increasing=True)
    covariance=np.linalg.inv((X/s[:,None]).T@(X/s[:,None]))
    coef=covariance@(X.T@(y/s**2));residual=(y-X@coef)/s
    loo=[]
    for j in range(len(t)):
        keep=np.arange(len(t))!=j
        c=np.linalg.lstsq(X[keep]/s[keep,None],y[keep]/s[keep],rcond=None)[0]
        loo.append(float((y[j]-X[j]@c)/s[j]))
    fits[str(degree)]=dict(coefficients=coef.tolist(),covariance=covariance.tolist(),chi2=float(residual@residual),
                         dof=len(t)-degree-1,loo_standardized_squared_error=float(np.dot(loo,loo)),
                         absolute_data_errors=True)
fit=fits['2'];coef=np.array(fit['coefficients']);cov=np.array(fit['covariance'])
grid=np.arange(10,21)/20
X=np.vander(grid-.75,3,increasing=True);r=X@coef;error=np.sqrt(np.einsum('ij,jk,ik->i',X,cov,X))
points=[]
for temp,radius,err in zip(grid,r,error):
    radius_string=f'{radius:.12f}'
    points.append(dict(temperature=f'{temp:.2f}',temperature_exact=str(Fraction(int(round(temp*20)),20)),
                       R2_fit=radius_string,R2_fit_standard_error=float(err),x2=float(Fraction(radius_string)/9),
                       radius_exact=str(Fraction(radius_string)/9),x2_fit_standard_error=float(err/9),
                       first_batch=bool(round(temp*20)%2==0)))
with (HERE/'radius-fit-grid.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(points[0]));w.writeheader();w.writerows(points)
record=dict(source='Berkowitz, Hanada, Rinaldi, Vranas, arXiv:1802.02985v2, Table 2',
            source_url='https://arxiv.org/abs/1802.02985',data=rows,fit_comparison=fits,chosen_degree=2,
            formula='R2(T)=a+b*(T-0.75)+c*(T-0.75)^2; x2(T)=R2(T)/9',
            empirical_not_exact_analytic_prediction=True,valid_interpolation_interval=[.5,1.],
            errors_assumed_independent=True,energy_bounds_conditioned_on_central_fit=True,
            radius_uncertainty_propagated_to_energy=False,points=points)
(HERE/'radius-fit.json').write_text(json.dumps(record,indent=2))
tt=np.linspace(.5,1,301);XX=np.vander(tt-.75,3,increasing=True);yy=XX@coef;ss=np.sqrt(np.einsum('ij,jk,ik->i',XX,cov,XX))
fig,ax=plt.subplots(figsize=(6.4,4.2));ax.errorbar(t,y,yerr=s,fmt='o',capsize=3,label='Hanada et al., Table 2')
ax.plot(tt,yy,label='Weighted quadratic fit');ax.fill_between(tt,yy-ss,yy+ss,alpha=.18,label=r'Fit $1\sigma$ (statistical)')
ax.set(xlabel=r'$T/\lambda^{1/3}$',ylabel=r'$R^2/\lambda^{2/3}=9x_2$');ax.legend(frameon=False);fig.tight_layout()
fig.savefig(HERE/'BFSS-radius-temperature-fit.png',dpi=180);fig.savefig(HERE/'BFSS-radius-temperature-fit.pdf');plt.close(fig)
print(json.dumps(dict(fits=fits,points=points),indent=2))
