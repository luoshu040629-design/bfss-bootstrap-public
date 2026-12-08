from pathlib import Path
import os,ast,json,hashlib,math,collections
os.environ['OPENBLAS_NUM_THREADS']='2'
os.environ['OMP_NUM_THREADS']='2'
import numpy as np
from scipy import io
R=Path(__file__).resolve().parent
policy=json.loads((R/'audit-policy.json').read_text())
issues=[]
def acceptance_ast(path):
    tree=ast.parse(path.read_text(encoding='utf-8'))
    return next(ast.dump(n.value,include_attributes=False) for n in ast.walk(tree)
                if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='primal_feasible' for t in n.targets))
for name,digest in policy['reference_files'].items():
    if hashlib.sha256((R/name).read_bytes()).hexdigest()!=digest:
        issues.append('Frozen reference hash changed: '+name)
same=acceptance_ast(R/'finite_primal_solver.py')==acceptance_ast(R/'solve_bfss_level7_primal_native_mosek.py')
if not same:issues.append('Acceptance predicate changed')
stats={str(lev):dict(directions=0,finiteN_passed=0,also_original_equations_passed=0,dual_diagnostics=0,dual_diagnostic_passed=0) for lev in (7,8)}
missing=[];failures=collections.Counter();provenance=[];entries=[]
for lev in (7,8):
 for j in range(27):
    xt=f'{(2936+400*j)/10000:.4f}'
    P=R/f'L{lev}-x{xt.replace(".","p")}'
    path=P/'results.json'
    if not path.exists():missing.extend(f'L{lev}:{xt}:{s}' for s in ('min','max'));continue
    results=json.loads(path.read_text())
    T=np.load(P/'parameterization.npz')
    A=io.mmread(P/'original-equality-double.mtx').tocsr()
    c=np.loadtxt(P/'constant.csv')
    inp=P/'finite-standard-input.json'
    digest=hashlib.sha256(inp.read_bytes()).hexdigest()
    model=json.loads(inp.read_text())
    old_model=dict(model);old_model.pop('SolverConfiguration',None)
    old_digest=hashlib.sha256(json.dumps(old_model).encode()).hexdigest()
    for sense in ('min','max'):
        hit=[d for d in results if d['direction']==sense]
        if len(hit)!=1:
            missing.append(f'L{lev}:{xt}:{sense}');continue
        d=hit[0];s=stats[str(lev)];s['directions']+=1
        tests={
            'finite_K':math.isfinite(d.get('KPrimalCandidate',float('nan'))),
            'reduced_PSD':d.get('MinReducedPrimalEigenvalue',-math.inf)>=-1e-7,
            'full_PSD':d.get('MinFullPrimalEigenvalue',-math.inf)>=-1e-7,
            'reduced_affine':d.get('ReducedPrimalEqualityResidual',math.inf)<1e-7,
            'full_affine':d.get('FullPrimalEqualityResidual',math.inf)<1e-7,
            'objective_replay':d.get('RawPrimalObjectiveDifference',math.inf)<1e-7,
        }
        passed=all(tests.values())
        if passed!=d.get('FiniteNStandardPassed',False):issues.append(f'{P.name}/{sense}: acceptance flag mismatch')
        if d.get('FaceTolerance')!=1e-12:issues.append(f'{P.name}/{sense}: face tolerance changed')
        if d.get('CertifiedOuterBound',False):issues.append(f'{P.name}/{sense}: candidate labeled certified')
        if d.get('SourceSHA256')!=digest:
            if d.get('SourceSHA256')==old_digest:
                provenance.append(dict(point=P.name,direction=sense,reason='Added SolverConfiguration metadata for separate dual diagnostic; numerical model unchanged',original_SHA256=old_digest,current_SHA256=digest))
            else:issues.append(f'{P.name}/{sense}: input hash mismatch')
        if 'Task' in d:
            sol=np.load(Path(d['Task']).with_suffix('.npz'))
            original=T['offset']+T['transfer']@sol['coordinates']
            residual=float(np.max(abs(A@original+c)))
            if not math.isclose(residual,d['OriginalMomentEqualityResidual'],rel_tol=1e-6,abs_tol=1e-11):
                issues.append(f'{P.name}/{sense}: original equality residual mismatch')
            if (residual<1e-7)!=d['OriginalMomentEqualityPass1e7']:
                issues.append(f'{P.name}/{sense}: original equality flag mismatch')
        if passed:
            s['finiteN_passed']+=1
            s['also_original_equations_passed']+=bool(d.get('OriginalMomentEqualityPass1e7'))
        else:
            for k,v in tests.items():
                if not v:failures[f'L{lev}:{k}']+=1
        entries.append(dict(point=P.name,direction=sense,passed=passed,tests=tests))
    dp=P/'lower-dual-diagnostic.json'
    if dp.exists():
        d=json.loads(dp.read_text());s=stats[str(lev)];s['dual_diagnostics']+=1
        passed=(d['MOSEKSolutionStatus']=='solsta.optimal' and d['DualStationarityResidual']<=1e-10
            and d['FullMinDualEigenvalue']>=-1e-12 and d['OriginCenterDifference']<1e-8 and d['RawPrimalObjectiveDifference']<1e-8)
        s['dual_diagnostic_passed']+=passed
        if passed!=d['FiniteNDualCertificatePassed']:issues.append(f'{P.name}: dual diagnostic flag mismatch')
        if d.get('OriginalCoordinateCertificateVerified',True):issues.append(f'{P.name}: unverified original-coordinate dual claim')
out=dict(acceptance_AST_identical=same,expected_directions=108,actual_directions=sum(s['directions'] for s in stats.values()),
         all_directions_completed=not missing,checks_consistent=not issues,issues=issues,missing_directions=missing,
         statistics=stats,failure_counts=dict(failures),metadata_only_provenance_updates=provenance,entries=entries)
(R/'verification.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in out.items() if k not in ('entries','missing_directions','metadata_only_provenance_updates')},indent=2))
