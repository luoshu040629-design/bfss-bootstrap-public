"""Independent algebra, ground energy, and time-step checks for this run."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
os.environ['OMP_NUM_THREADS']='2'
import json
import numpy as np
import gaussian_bfss as b

model=b.GaussianBFSS(3)
rng=np.random.default_rng(17)
mu=rng.normal(size=model.n);v=rng.normal(size=model.n)
def force(u):
    ad=model.adjoints(u)
    return np.einsum('jab,jbc,ic->ia',ad,ad,u.reshape(9,model.g),optimize=True).ravel()/model.N
def matrix_potential(u):
    Y=np.einsum('ia,ajk->ijk',u.reshape(9,model.g),model.ts)
    comm=Y[:,None]@Y[None,:]-Y[None,:]@Y[:,None]
    return -np.einsum('ijab,ijba->',comm,comm).real/(4*model.N)
h=1e-6
hessian_error=float(np.max(np.abs((force(mu+h*v)-force(mu-h*v))/(2*h)
                                 +model.curvature(np.outer(mu,mu))@v)))
gradient_error=float(abs((matrix_potential(mu+h*v)-matrix_potential(mu-h*v))/(2*h)+force(mu)@v)
                     /max(1,abs(force(mu)@v)))
iso_error=float(np.max(np.abs(model.curvature(.2*np.eye(model.n))-16*.2*np.eye(model.n))))
native=b.thermal_parameters();matched=b.thermal_parameters(b.X2)
saved=b.TEMP;b.TEMP=1e-8;ground=b.thermal_parameters()['energy_per_color'];b.TEMP=saved
checks={**model.checks,'direct_matrix_potential_gradient_relative_error':gradient_error,
        'force_hessian_absolute_error':hessian_error,'isotropic_curvature_error':iso_error,
        'paper_ground_energy':ground,'native_thermal_gradient_residual':native['gradient_residual'],
        'matched_thermal_gradient_residual':matched['gradient_residual']}
assert max(gradient_error,hessian_error,iso_error)<1e-7
assert abs(ground-3.9692)<5e-6
model5=b.GaussianBFSS(5)
t,c,e,a,raw=model5.simulate(matched,20311011)
tt,cc,ee,aa,rawtight=model5.simulate(matched,20311011,rtol=2e-10,atol=2e-12,max_step=.01)
checks['step_refinement_N5_max_C_change']=float(np.max(np.abs(c-cc)))
checks['step_refinement_N5_max_equal_time_change']=float(np.max(np.abs(e-ee)))
checks['N5_energy_relative_drift']=a['energy_relative_drift']
checks['N5_symplectic_residual']=a['symplectic_residual']
checks['N5_fermion_purity_residual']=a['fermion_purity_residual']
assert max(checks[k] for k in checks if k.startswith(('step_refinement','N5_')))<1e-7
params=matched
checks['native_Csecond_analytic']=-16*native['radius']**2+b.AF*np.sqrt(native['c'])/9
checks['native_stationary_Csecond']=-native['k']
checks['matched_Csecond_analytic']=-16*matched['radius']**2+b.AF*np.sqrt(matched['c'])/9
checks['matched_stationary_Csecond']=-matched['k']
checks['native_stationarity_initial_residual']=abs(checks['native_Csecond_analytic']+native['k'])
checks['matched_stationarity_initial_residual']=abs(checks['matched_Csecond_analytic']+matched['k'])
checks['initial_Cprime_planar_real']=0.
checks['initial_Cprime_planar_imag']=-.5
checks['bootstrap_input_x2']=b.X2
checks['native_radius_relative_difference']=(native['radius']/b.X2-1)
checks['passed_numerical_tolerance']=1e-7
(b.ROOT/'verification.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
print(json.dumps(checks,indent=2))
