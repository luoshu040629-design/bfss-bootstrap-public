"""Fresh full-model candidate search; acceptance requires original-source replay.

Use the independently proved identity face. Numerically invisible coordinates
are fixed only during candidate generation; stationarity is checked in every
original reduced coordinate, including those not searched. No candidate is a
certified physical bound merely because MOSEK reports optimal.
"""
from pathlib import Path
import os,sys,json,time,argparse
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
ROOT=Path(__file__).resolve().parent.parent;HERE=Path(__file__).parent
sys.path[:0]=[str(ROOT/'gmp-full-20261020/multicore/hpc'),str(ROOT),'D:/CodexRuns/bfss-level8-static/numeric-audit-deps']
import numpy as np
from scipy import sparse,linalg
import mosek
from thermal_model import unpack
from objective_spec import OBJECTIVE_ROWS

def main(direction,seconds,face=True,whiten=False,pivot=False,objective='energy',output=None,form='dual',equilibrate_from=None,absolute_last_cones=0,objective_scale=1.):
    if objective_scale<=0:raise ValueError('Objective scale must be positive')
    objective_row=OBJECTIVE_ROWS[objective]
    out=Path(output) if output else HERE/(direction+('-face' if face else '-full')+('-image' if whiten else '')+('-pivot' if pivot else '')+('' if objective=='energy' else '-'+objective))
    out.mkdir(parents=True,exist_ok=True)
    def status(stage,**kw):
        v=dict(stage=stage,updated=time.strftime('%Y-%m-%d %H:%M:%S'),direction=direction)
        v.update(kw)
        v['objective']=objective
        (out/'status.json').write_text(json.dumps(v,indent=2));print(json.dumps(v),flush=True)
    G0=sparse.load_npz(HERE/'G.npz');O=sparse.load_npz(HERE/'O.npz')
    arr=np.load(HERE/'arrays.npz');f0=arr['f'];o=arr['o']
    O=sparse.vstack([O,O[1]+O[2]],format='csr');o=np.r_[o,o[1]+o[2]]
    c=O[objective_row].toarray().ravel()
    inspection=json.loads((HERE/'inspection.json').read_text())
    dims=[b['dimension'] for b in inspection['blocks']]
    offsets=np.r_[0,np.cumsum([n*(n+1)//2 for n in dims])]
    proof_path=HERE/'identity-face/identity-exposure-proof.json'
    if not proof_path.exists():proof_path=ROOT/'finiteN-method-20261019/identity-face/identity-exposure-proof.json'
    proof=json.loads(proof_path.read_text())
    assert proof['passed'] and all(x['exact_decimal_rational_identity'] for x in proof['proofs'])
    kernels={}
    if face:
        for rec in proof['kernels']:kernels.setdefault(rec['block'],[]).append({int(i):float(v) for i,v in rec['entries'].items()})
    selected=[];newdims=[];bi=[];ii=[];jj=[];face_report=[]
    for b,n in enumerate(dims):
        kk=kernels.get(b,[]);piv=[min(k) for k in kk]
        assert len(piv)==len(set(piv))
        keep=[i for i in range(n) if i not in piv];Q=np.eye(n)[:,keep]
        for k,p in zip(kk,piv):
            for j,v in k.items():
                if j!=p:Q[p]-=v/k[p]*Q[j]
        local=[i*(i+1)//2+j for ai,i in enumerate(keep) for j in keep[:ai+1]]
        sel=np.array(local,dtype=int)+offsets[b]
        if kk:
            # Verify ALL affine coefficients, including source roundoff terms.
            tr=[];tc=[];tv=[];pairs=[(i,j) for i in range(len(keep)) for j in range(i+1)]
            for i in range(n):
                for j in range(i+1):
                    row=i*(i+1)//2+j
                    for z,(a,d) in enumerate(pairs):
                        v=Q[i,a]*Q[j,d]+(Q[i,d]*Q[j,a] if a!=d else 0)
                        if v:tr.append(row);tc.append(z);tv.append(v)
            R=sparse.coo_matrix((tv,(tr,tc)),shape=(n*(n+1)//2,len(sel))).tocsr()
            residual=G0[offsets[b]:offsets[b+1]]-R@G0[sel]
            error=max(np.max(abs(residual.data),initial=0.),np.max(abs(f0[offsets[b]:offsets[b+1]]-R@f0[sel]),initial=0.))
            if error>1e-45:raise ArithmeticError(f'Face reconstruction failed: block {b+1}, {error}')
            face_report.append(dict(block=b+1,original=n,reduced=len(keep),max_affine_error=float(error)))
        selected.extend(sel.tolist());newdims.append(len(keep))
        for i in range(len(keep)):
            for j in range(i+1):bi.append(b);ii.append(i);jj.append(j)
    selected=np.array(selected);bi=np.array(bi);ii=np.array(ii);jj=np.array(jj)
    G=G0[selected].tocsr();f=f0[selected]
    norm=np.asarray(abs(G0).max(axis=0).toarray()).ravel()
    active=np.flatnonzero(np.maximum(norm,abs(c))>=1e-40)
    omitted=np.setdiff1d(np.arange(G.shape[1]),active)
    # This is a numerical candidate section, NOT a claim of exact zero columns.
    report=dict(original_reduced_coordinates=G.shape[1],searched_coordinates=len(active),
        fixed_candidate_coordinates=omitted.tolist(),maximum_unsearched_column=float(max(norm[omitted],default=0)),
        face=face_report,original_cones=len(dims),all_original_audit_required=True,
        exact_full_model_equivalence_claimed=False,threshold='1e-7',objective=objective,objective_row=objective_row,
        physical_energy_nonnegativity_unchanged=True,mosek_form=form)
    R=sparse.coo_matrix((np.ones(len(active)),(active,np.arange(len(active)))),shape=(G0.shape[1],len(active))).tocsr()
    if whiten or pivot:
        saved=np.load(HERE/'physical-image.npz');physical=saved['columns'];ev=saved['eigenvalues'];V=saved['eigenvectors']
        pos=ev>ev[-1]*1e-12;Q=saved['scale'][:,None]*V[:,pos]/np.sqrt(ev[pos])[None,:]
        other=np.setdiff1d(active,physical)
        if pivot:
            _,_,piv=linalg.qr((V[:,pos]*np.sqrt(ev[pos])).T,mode='economic',pivoting=True)
            independent=np.r_[physical[piv[:sum(pos)]],other]
            R=sparse.coo_matrix((np.ones(len(independent)),(independent,np.arange(len(independent)))),shape=(G0.shape[1],len(independent))).tocsr()
            report['independent_columns']=independent.tolist()
        else:
            r,cq=np.meshgrid(physical,np.arange(Q.shape[1]),indexing='ij')
            R=sparse.coo_matrix((np.r_[Q.ravel(),np.ones(len(other))],
                (np.r_[r.ravel(),other],np.r_[cq.ravel(),Q.shape[1]+np.arange(len(other))])),
                shape=(G0.shape[1],Q.shape[1]+len(other))).tocsr()
        report.update(numerical_image_rank=int(sum(pos)),physical_columns=len(physical),
            searched_coordinates=R.shape[1],image_rank_threshold=1e-12,
            omitted_directions_still_in_original_stationarity_audit=True)
        status('transforming-image',physical_columns=len(physical),image_rank=int(sum(pos)))
    (out/'candidate-method.json').write_text(json.dumps(report,indent=2))
    scale=[];at=0
    mag=np.maximum(abs(f),np.asarray(abs(G).max(axis=1).toarray()).ravel())
    if equilibrate_from:
        anchor=np.loadtxt(Path(equilibrate_from)/f'{direction}-x.txt')
        assert len(anchor)==G.shape[1]
        mag=np.maximum(mag,abs(f+G@anchor))
        report['equilibrate_from']=str(equilibrate_from)
        report['equilibration']='positive diagonal congruence from source coefficients and candidate magnitudes'
        (out/'candidate-method.json').write_text(json.dumps(report,indent=2))
    for n in newdims:
        size=n*(n+1)//2;M=unpack(mag[at:at+size],n)
        d=1/np.sqrt(np.maximum(abs(np.diag(M)),max(np.max(abs(M))*1e-12,1e-12)))
        scale.extend(d[i]*d[j] for i in range(n) for j in range(i+1));at+=size
    scale=np.array(scale)
    if absolute_last_cones:
        assert all(n==1 for n in newdims[-absolute_last_cones:])
        scale[-absolute_last_cones:]=1.
    Gs=(sparse.diags(scale)@G@R).tocsr();cr=np.asarray(R.T@c).ravel()
    cn=np.sqrt(np.asarray(Gs.power(2).T@np.where(ii==jj,1.,2.)).ravel()+cr**2)
    cs=1/np.maximum(cn,1e-30);Gs=(Gs@sparse.diags(cs)).tocoo()
    np.savez_compressed(out/'search-transforms.npz',selected=selected,dimensions=newdims,entry_scale=scale,coordinate_scale=cs)
    sign=1 if direction=='lower' else -1
    status('solving',coordinates=R.shape[1],cones=len(newdims),face_blocks=len(face_report),fixed_candidate_coordinates=len(omitted),nnz=Gs.nnz)
    with (out/'mosek.log').open('w') as log,mosek.Env() as env,env.Task() as task:
        task.set_Stream(mosek.streamtype.log,lambda s:(log.write(s),log.flush()))
        if form=='primal':
            from mosek_affine_psd import assemble,recover
            mapping=assemble(task,Gs,scale*f,newdims,sign*cr*cs*objective_scale)
        else:
            task.appendcons(R.shape[1]);rhs=sign*cr*cs*objective_scale
            task.putconboundlist(list(range(R.shape[1])),[mosek.boundkey.fx]*R.shape[1],rhs.tolist(),rhs.tolist())
            task.appendbarvars(newdims)
            task.putbarablocktriplet(Gs.col.tolist(),bi[Gs.row].tolist(),ii[Gs.row].tolist(),jj[Gs.row].tolist(),Gs.data.tolist())
            nz=np.flatnonzero(f);task.putbarcblocktriplet(bi[nz].tolist(),ii[nz].tolist(),jj[nz].tolist(),(scale[nz]*f[nz]).tolist())
        task.putobjsense(mosek.objsense.minimize);task.putintparam(mosek.iparam.num_threads,4)
        task.putintparam(mosek.iparam.intpnt_max_iterations,250)
        task.putdouparam(mosek.dparam.optimizer_max_time,seconds)
        task.putdouparam(mosek.dparam.intpnt_co_tol_near_rel,1.)
        for p in (mosek.dparam.intpnt_co_tol_pfeas,mosek.dparam.intpnt_co_tol_dfeas,mosek.dparam.intpnt_co_tol_rel_gap):task.putdouparam(p,1e-10)
        start=time.time();term=task.optimize();sta=str(task.getsolsta(mosek.soltype.itr))
        result=dict(accepted=False,objective=objective,objective_row=objective_row,solver_status=sta,termination=str(term),seconds=time.time()-start,original_source_audit_required=True,mosek_form=form,direction=direction,mosek_version=mosek.Env.getversion())
        result['mosek_internal']={name:task.getdouinf(getattr(mosek.dinfitem,name)) for name in
                                 ('intpnt_primal_feas','intpnt_dual_feas','intpnt_primal_obj','intpnt_dual_obj')}
        if task.solutiondef(mosek.soltype.itr) and 'infeas' not in sta:
            if form=='primal':
                u,weights=recover(task,mapping,newdims)
                z=np.asarray(R@(cs*u)).ravel()
                primal_blocks=scale*(f+G@z)
            else:
                z=np.asarray(R@(-cs*np.asarray(task.gety(mosek.soltype.itr)))).ravel()
                weights=[];primal_blocks=[]
                for b,n in enumerate(newdims):
                    M=np.zeros((n,n));v=task.getbarxj(mosek.soltype.itr,b);at=0
                    for j in range(n):
                        for i in range(j,n):M[i,j]=M[j,i]=v[at];at+=1
                    weights.extend(M[i,j]*(1 if i==j else 2) for i in range(n) for j in range(i+1))
                    S=np.zeros((n,n));sv=task.getbarsj(mosek.soltype.itr,b);at=0
                    for j in range(n):
                        for i in range(j,n):S[i,j]=S[j,i]=sv[at];at+=1
                    primal_blocks.extend(S[i,j] for i in range(n) for j in range(i+1))
            w=np.zeros(len(f0));w[selected]=scale*np.array(weights)/objective_scale
            for name,a in [('x',z),('w',w),('lambda',np.zeros(1))]:np.savetxt(out/f'{direction}-{name}.txt',a,fmt='%.17g')
            pr=float(o[objective_row]+c@z);du=float(o[objective_row]-f0@w/sign)
            result.update(objective_primal=pr,objective_dual=du,gap=abs(pr-du),objective_scale=objective_scale,
                reduced_stationarity=float(np.max(abs(sign*c-G0.T@w))),maximum_coordinate=float(np.max(abs(z))))
            result.update({objective+'_primal':pr,objective+'_dual':du})
            result['observables_primal']=dict(zip(OBJECTIVE_ROWS,map(float,o+O@z)))
            np.savez_compressed(out/'certificate.npz',x=z,w=w,primal_slack=np.array(primal_blocks)/scale)
        (out/f'{direction}-solver.json').write_text(json.dumps(result,indent=2));status('candidate-finished',**result)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--direction',default='upper',choices=['lower','upper']);p.add_argument('--seconds',type=float,default=600)
    p.add_argument('--no-face',action='store_true');p.add_argument('--whiten',action='store_true');p.add_argument('--pivot',action='store_true')
    p.add_argument('--objective',choices=list(OBJECTIVE_ROWS),default='energy');p.add_argument('--output');p.add_argument('--workpoint')
    p.add_argument('--form',choices=['dual','primal'],default='dual')
    p.add_argument('--equilibrate-from')
    p.add_argument('--absolute-last-cones',type=int,default=0)
    p.add_argument('--objective-scale',type=float,default=1.)
    a=p.parse_args()
    if a.workpoint:HERE=Path(a.workpoint)
    main(a.direction,a.seconds,not a.no_face,a.whiten,a.pivot,a.objective,a.output,a.form,a.equilibrate_from,a.absolute_last_cones,a.objective_scale)
