"""Finite-N style high-precision original-equation and dual-certificate repair.

Double precision is used only as an iterative-refinement preconditioner.
Arithmetic precision follows the input magnitude and stored digits; saving
retains the computed precision. No physical cone is removed.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
import argparse,json,time,shutil
import numpy as np
import mpmath as mp
from scipy import sparse
from scipy.sparse.linalg import splu,lsmr
from certificate_precision import precision_for_files, format_mpf
from objective_spec import OBJECTIVE_ROWS, with_bosonic_row

ROOT=Path(__file__).parent

def refine(data,source,out,direction,face,cache,dual_repair='iterative',elimination_records=None):
    data,source,out,face,cache=map(Path,(data,source,out,face,cache));out.mkdir(parents=True,exist_ok=True)
    objective=json.loads((source/f'{direction}-solver.json').read_text()).get('objective','energy')
    objective_row=OBJECTIVE_ROWS[objective]
    mp.mp.dps=precision_for_files([source/f'{direction}-preliminary-x.txt',source/f'{direction}-unfolded-w.txt'])
    def status(stage,**kw):
        rec=dict(stage=stage,direction=direction,updated=time.strftime('%Y-%m-%d %H:%M:%S'),**kw)
        (out/f'{direction}-refinement-status.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec),flush=True)
    meta=json.loads((data/'manifest.json').read_text());info=json.loads((source/'model-summary.json').read_text())
    proof=json.loads((face/'identity-exposure-proof.json').read_text())
    def rational(s):
        q=Fraction(s);return mp.mpf(q.numerator)/q.denominator
    beta=1/rational(info['temperature']);radius=rational(info['radius'])
    @lru_cache(maxsize=100000)
    def number(s):return mp.mpf(str(s).replace('D','e'))
    def chunk(name):
        obj=json.loads((data/name).read_text());rows=[{} for _ in range(obj['rows'])];b=[mp.mpf(0)]*len(rows)
        for kind in ('matrix','constant'):
            for term in obj[kind]:
                fac=beta**term['beta_power']*radius**term['radius_power']
                for pos,s in zip(term['positions'],term['values']):
                    i=pos[0]-1;v=number(s)*fac
                    if kind=='constant':b[i]+=v
                    else:
                        j=pos[1]-1;rows[i][j]=rows[i].get(j,mp.mpf(0))+v
        return rows,b
    status('loading-high-precision-equalities')
    eq=[];h=[]
    for name in meta['EqualityFiles']:
        rows,b=chunk(name);eq.extend(rows);h.extend(b)
    n_original_eq=len(eq)
    for item in json.loads((face/'implied-source-rows.json').read_text()):
        eq.append({int(j):number(v) for j,v in item.items() if int(j)>=0});h.append(number(item.get('-1','0')))
    coords=np.load(source/'affine-coordinates.npz');pr=coords['pivot_rows'];pc=coords['pivot_columns']
    E=sparse.load_npz(cache/'E.npz');E=sparse.vstack([E,sparse.load_npz(face/'implied-equalities.npz')],format='csr')
    A=E[pr][:,pc].tocsr();rs=1/np.maximum(1.,np.asarray(abs(A).max(axis=1).toarray()).ravel())
    As=sparse.diags(rs)@A;cs=1/np.maximum(1e-30,np.asarray(abs(As).max(axis=0).toarray()).ravel())
    lu=splu((As@sparse.diags(cs)).tocsc())
    raw=np.load(source/f'{direction}-before-face-lift.npz')
    dec=lambda values:[mp.mpf(format(float(v),'.17g')) for v in values]
    x=dec(raw['x']);lam=dec(raw['lambda_extended']);w=dec(raw['w_unfolded'])
    # Reused high-precision affine data / dual polishing must not be
    # demoted to doubles while passing through the diagnostic NPZ file.
    if (source/f'{direction}-preliminary-x.txt').exists():
        x=[mp.mpf(v) for v in (source/f'{direction}-preliminary-x.txt').read_text().split()]
    if (source/f'{direction}-unfolded-w.txt').exists():
        w=[mp.mpf(v) for v in (source/f'{direction}-unfolded-w.txt').read_text().split()]
    history=[]
    for iteration in range(9):
        residual=[-h[i]-mp.fsum(v*x[j] for j,v in eq[i].items()) for i in pr]
        error=max(map(abs,residual),default=mp.mpf(0));history.append(str(error))
        status('refining-original-primal',iteration=iteration,residual=str(error))
        if error<mp.mpf('1e-65'):break
        correction=cs*lu.solve(rs*np.array([float(v) for v in residual]))
        for j,v in zip(pc,dec(correction)):x[j]+=v
    orows,oc=chunk('observables.json');sign=1 if direction=='lower' else -1
    orows,oc=with_bosonic_row(orows,oc)
    target=[mp.mpf(0)]*len(x)
    for j,v in orows[objective_row].items():target[j]=sign*v
    offset=0
    for name in meta['PSDFiles']:
        rows,b=chunk(name)
        for i,row in enumerate(rows):
            for j,v in row.items():target[j]-=v*w[offset+i]
        offset+=len(rows)
    for j,v in orows[0].items():target[j]-=v*w[offset]
    selected=set(map(int,pr));index={int(j):k for k,j in enumerate(pc)}
    rhs=[target[j] for j in pc]
    for i,row in enumerate(eq):
        if i in selected:continue
        for j,v in row.items():
            if j in index:rhs[index[j]]-=v*lam[i]
    dual_history=[]
    for iteration in range(0 if dual_repair=='lsmr' else 9):
        residual=rhs.copy()
        for i in pr:
            for j,v in eq[i].items():
                if j in index:residual[index[j]]-=v*lam[i]
        error=max(map(abs,residual),default=mp.mpf(0));dual_history.append(str(error))
        status('refining-original-dual',iteration=iteration,residual=str(error))
        if error<mp.mpf('1e-65'):break
        correction=rs*lu.solve(cs*np.array([float(v) for v in residual]),trans='T')
        for i,v in zip(pr,dec(correction)):lam[i]+=v
    krylov_history=[]
    if dual_repair=='gmres':
        residual=rhs.copy()
        transpose=[[] for _ in pc]
        for k,i in enumerate(pr):
            for j,v in eq[i].items():
                if j in index:
                    residual[index[j]]-=v*lam[i]
                    transpose[index[j]].append((k,mp.nstr(v,mp.mp.dps)))
        from high_precision_refinement import fgmres
        correction,krylov_history=fgmres(transpose,[mp.nstr(v,mp.mp.dps) for v in residual],
            lambda v:rs*lu.solve(cs*v,trans='T'),bits=max(512,int(mp.mp.dps*3.322)+32),
            report=lambda rec:status('refining-original-dual-gmres',**rec))
        for i,v in zip(pr,correction):lam[i]+=mp.mpf(v)
    if dual_repair=='retained':
        if not elimination_records:raise ValueError('Retained elimination records required')
        residual=rhs.copy();matrix=[]
        for i in pr:
            row=[]
            for j,v in eq[i].items():
                if j in index:
                    residual[index[j]]-=v*lam[i]
                    row.append((index[j],mp.nstr(v,mp.mp.dps)))
            matrix.append(row)
        from high_precision_refinement import retained_transpose_solve
        correction,krylov_history=retained_transpose_solve(matrix,
            [mp.nstr(v,mp.mp.dps) for v in residual],pr,pc,elimination_records,
            bits=max(512,int(mp.mp.dps*3.322)+32),
            report=lambda rec:status('refining-original-dual-retained',**rec))
        for i,v in zip(pr,correction):lam[i]+=mp.mpf(v)
    if dual_repair=='lsmr':
        # Use all equality rows to avoid enormous multipliers caused by a
        # nearly singular square subset. Row scaling changes only multiplier
        # coordinates; final stationarity is checked in original units.
        lam=[mp.mpf(0)]*len(eq)
        scale=1/np.maximum(np.sqrt(np.asarray(E.power(2).sum(axis=1)).ravel()),1e-30)
        matrix=(E.T@sparse.diags(scale)).tocsr()
        for iteration in range(4):
            residual=target.copy()
            for i,row in enumerate(eq):
                for j,v in row.items():residual[j]-=v*lam[i]
            before=max(map(abs,residual),default=mp.mpf(0))
            status('refining-original-dual-lsmr',iteration=iteration,residual=str(before))
            if before<mp.mpf('1e-9'):break
            sol=lsmr(matrix,np.array([float(v) for v in residual]),atol=1e-13,btol=1e-13,
                     conlim=1e14,maxiter=20000)
            correction=dec(scale*sol[0])
            for i,v in enumerate(correction):lam[i]+=v
            residual=target.copy()
            for i,row in enumerate(eq):
                for j,v in row.items():residual[j]-=v*lam[i]
            error=max(map(abs,residual),default=mp.mpf(0));krylov_history.append(str(error))
            status('refining-original-dual-lsmr',iteration=iteration,verified_max_residual=str(error),
                   lsmr_iterations=int(sol[2]),lsmr_status=int(sol[1]),
                   maximum_multiplier=str(max(map(abs,lam))))
            if error>=before*mp.mpf('.99'):break
    L=sparse.load_npz(face/'face-row-map.npz').tocsr()
    for i in range(L.shape[0]):
        for k in range(L.indptr[i],L.indptr[i+1]):w[L.indices[k]]+=mp.mpf(int(L.data[k]))*lam[n_original_eq+i]
    lam=lam[:n_original_eq]
    dims=info['dimensions'];offsets=np.r_[0,np.cumsum([d*(d+1)//2 for d in dims])]
    groups={}
    for item in proof['kernels']:groups.setdefault(item['block'],[]).append(item)
    shifts={};lift_reports=[]
    for b,items in groups.items():
        n=dims[b];D=mp.matrix(n);at=int(offsets[b])
        for i in range(n):
            for j in range(i+1):D[i,j]=D[j,i]=w[at]/(1 if i==j else 2);at+=1
        P=mp.matrix(n,len(items));Ncols=[];covered=set();e=[]
        for k,item in enumerate(items):
            entries={int(i):number(v) for i,v in item['entries'].items()};norm=mp.sqrt(sum(v*v for v in entries.values()))
            for i,v in entries.items():P[i,k]=v/norm
            e.append(number(item['weight'])*norm**2);covered.update(entries)
            if len(entries)==2:
                ids=list(entries);v=mp.matrix(n,1);v[ids[0]]=entries[ids[1]]/norm;v[ids[1]]=-entries[ids[0]]/norm;Ncols.append(v)
            elif len(entries)!=1:raise ValueError('Unsupported exposing kernel shape')
        for i in range(n):
            if i not in covered:v=mp.matrix(n,1);v[i]=1;Ncols.append(v)
        N=mp.matrix(n,len(Ncols))
        for j,v in enumerate(Ncols):
            for i in range(n):N[i,j]=v[i]
        C=N.T*D*N+(mp.mpf('1e-8')/2)*mp.eye(N.cols);B=P.T*D*N;Ap=P.T*D*P
        try:
            chol=mp.cholesky(C);sol=mp.matrix(C.rows,B.rows)
            for j in range(B.rows):
                col=mp.cholesky_solve(C,B.T[:,j])
                for i in range(C.rows):sol[i,j]=col[i]
            inv=mp.diag([1/mp.sqrt(v) for v in e]);S=inv*(B*sol-Ap-mp.mpf('5e-9')*mp.eye(P.cols))*inv
            amount=1+mp.norm(S)
            shifts[b]=amount;lift_reports.append(dict(block=b,possible=True,needed=str(amount)))
        except ValueError:
            lift_reports.append(dict(block=b,possible=False,reason='dual restriction is not PSD at fixed tolerance'))
        status('checking-finite-dual-lift',block=b,completed=len(lift_reports),total=len(groups))
    common=max(shifts.values(),default=mp.mpf(0)) if len(shifts)==len(groups) else mp.mpf(0)
    if common:
        for b,items in groups.items():
            for item in items:
                coeff={int(i):number(v) for i,v in item['entries'].items()};weight=common*number(item['weight'])
                for i,vi in coeff.items():
                    for j,vj in coeff.items():
                        at=int(offsets[b]+max(i,j)*(max(i,j)+1)//2+min(i,j));w[at]+=weight*vi*vj
    # Save only decimal certificates; do not demote the lifted values to float.
    shutil.copy2(source/'model-summary.json',out/'model-summary.json')
    result=json.loads((source/f'{direction}-solver.json').read_text())
    result.update(accepted=False,high_precision_refinement=True,certificate_digits=mp.mp.dps+8,
        raw_solver_diagnostics_are_before_refinement=True)
    (out/f'{direction}-solver.json').write_text(json.dumps(result,indent=2))
    for name,values in [('x',x),('lambda',lam),('w',w)]:
        (out/f'{direction}-{name}.txt').write_text('\n'.join(format_mpf(v) for v in values)+'\n')
    eqmax=max(abs(h[i]+mp.fsum(v*x[j] for j,v in eq[i].items())) for i in range(n_original_eq))
    report=dict(primal_refinement_history=history,dual_refinement_history=dual_history,
        dual_repair=dual_repair,dual_krylov_verified_residuals=krylov_history,
        original_equalities_max=str(eqmax),coupled_exposer_amount=str(common),dual_lift=lift_reports,
        full_original_psd_required=True,working_digits=mp.mp.dps,accepted=False)
    (out/f'{direction}-refinement.json').write_text(json.dumps(report,indent=2))
    status('high-precision-certificate-saved',original_equality_max=str(eqmax),coupled_exposer_amount=str(common))
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--output',required=True)
    p.add_argument('--direction',choices=['lower','upper'],required=True)
    p.add_argument('--data',default=str(ROOT/'data'));p.add_argument('--face',default=str(ROOT/'finiteN-method-20261019/identity-face'))
    p.add_argument('--cache',default=str(ROOT/'finiteN-method-20261019/rank-refinement/original-cache'))
    p.add_argument('--dual-repair',choices=['iterative','gmres','retained','lsmr'],default='iterative')
    p.add_argument('--elimination-records')
    a=p.parse_args();refine(a.data,a.source,a.output,a.direction,a.face,a.cache,a.dual_repair,a.elimination_records)
