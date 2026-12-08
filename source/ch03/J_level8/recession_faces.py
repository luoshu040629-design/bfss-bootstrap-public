"""Find exact exposed rows of the homogeneous zero-objective recession system."""
import argparse
import json
import sys
from fractions import Fraction
from build_radial_sdp import kernel, read, readgz, savegz
from close_exact_dynamics import enc,dec,substitute
from eliminate_graded_kinematics import reduce_source,replay
from fermionic_kinematics import HERE,ONE,ZERO,plus


def positive(v):
    a,b=v.a,v.b
    if not b:return a>0
    if not a:return b>0
    if (a>0)==(b>0):return a>0
    return (a>0)==(a*a>2*b*b)


def cluster_positive_weights(W):
    import clarabel
    import numpy as np
    from scipy import sparse
    m,n=W.shape
    I=sparse.eye(n,format="csc");Z=sparse.csc_matrix((n,n))
    # W lambda = 0, lambda >= t >= 0, t <= 1.
    A=sparse.bmat([[W,sparse.csc_matrix((m,n))],[-I,I],[Z,-I],[Z,I]],format="csc")
    settings=clarabel.DefaultSettings()
    settings.verbose=False
    settings.max_threads=2
    settings.time_limit=900.
    result=clarabel.DefaultSolver(sparse.csc_matrix((2*n,2*n)),np.r_[np.zeros(n),-np.ones(n)],
        A,np.r_[np.zeros(m+2*n),np.ones(n)],
        [clarabel.ZeroConeT(m),clarabel.NonnegativeConeT(3*n)],settings).solve()
    print("POSITIVE_RELATION_PROPOSAL",result.status,flush=True)
    v=np.asarray(result.x[:n])
    if np.isfinite(v).all() and np.max(v)>.5:return v
    return None


def positive_relation(forms):
    """A floating point LP proposes positive weights; all accepted weights are exact."""
    sys.path.append("D:/CodexRuns/bfss-level8-static/python-mosek11/Lib/site-packages")
    import numpy as np
    from scipy import sparse
    from scipy.optimize import linprog
    from fermionic_kinematics import Q2
    if not forms:return {}
    js=sorted({j for r in forms for j in r})
    lookup={j:i for i,j in enumerate(js)}
    cols=[];idx=[];values=[]
    for i,row in enumerate(forms):
        for j,v in row.items():
            cols.append(i);idx.append(lookup[j]);values.append(float(v))
    W=sparse.coo_matrix((values,(idx,cols)),shape=(len(js),len(forms))).tocsr()
    n=len(forms)
    if n>=5000 and sys.platform=="win32":
        from mosek_endpoint_check import mosek
        # lambda = slack + t. Maximize sum(t), 0 <= t <= 1.
        # No coupling inequalities or identity rows are then necessary.
        with mosek.Env() as env,env.Task() as task:
            task.putintparam(mosek.iparam.num_threads,2)
            task.putintparam(mosek.iparam.intpnt_basis,mosek.basindtype.never)
            task.appendcons(len(js));task.appendvars(2*n)
            task.putconboundlistconst(range(len(js)),mosek.boundkey.fx,0.,0.)
            task.putvarboundlistconst(range(n),mosek.boundkey.lo,0.,0.)
            task.putvarboundlistconst(range(n,2*n),mosek.boundkey.ra,0.,1.)
            task.putclist(range(n,2*n),[-1.]*n)
            coo=W.tocoo()
            task.putaijlist(coo.row,coo.col,coo.data)
            task.putaijlist(coo.row,coo.col+n,coo.data)
            print("POSITIVE_RELATION_LP",n,len(js),flush=True)
            task.optimize()
            x=np.array(task.getxx(mosek.soltype.itr))
            proposal=x[:n]+x[n:]
    elif n>=5000:
        print("POSITIVE_RELATION_LP",n,len(js),flush=True)
        proposal=cluster_positive_weights(W)
        if proposal is None:
            res=linprog(np.r_[np.zeros(n),-np.ones(n)],A_eq=sparse.hstack([W,W]),
                        b_eq=np.zeros(len(js)),bounds=[(0,None)]*n+[(0,1)]*n,method="highs-ipm")
            if not res.success:return {}
            proposal=res.x[:n]+res.x[n:]
    else:
        I=sparse.eye(n,format="csr")
        res=linprog(np.r_[np.zeros(n),-np.ones(n)],A_ub=sparse.hstack([-I,I]),b_ub=np.zeros(n),
            A_eq=sparse.hstack([W,sparse.csr_matrix(W.shape)]),b_eq=np.zeros(len(js)),
            bounds=[(0,None)]*n+[(0,1)]*n,method="highs")
        if res.success:proposal=res.x[:n]
        elif sys.platform!="win32":
            proposal=cluster_positive_weights(W)
            if proposal is None:return {}
        else:raise ArithmeticError(res.message)
    choices=[i for i,v in enumerate(proposal) if v>.5]
    while choices:
        eqs={}
        for col,i in enumerate(choices):
            for j,v in forms[i].items():eqs.setdefault(j,{})[col]=v
        eq=[(r,ZERO) for r in eqs.values()]
        m,_=reduce_source(eq,len(choices))
        vals=[Q2(str(Fraction(str(proposal[i])).limit_denominator(10**10))) for i in choices]
        cert={i:sum((a*vals[j] for j,a in m[k].items()),ZERO) for k,i in enumerate(choices)}
        negative={i for i,v in cert.items() if positive(-v)}
        if negative:
            print("RESTRICT_RELATION_SUPPORT",len(choices),len(negative),flush=True)
            choices=[i for i in choices if i not in negative and cert[i]]
            continue
        cert={i:v for i,v in cert.items() if v}
        total={}
        for i,v in cert.items():plus(total,forms[i],v)
        assert not total and all(positive(v) for v in cert.values())
        return cert
    return {}


def main(base):
    from replay_recession import try_neighbor
    if try_neighbor(base,fit=base.relative_to(HERE).parts[0].startswith("SDP-139-")):
        return
    src=base/"reduced"
    dest=base/"recession"
    dest.mkdir(exist_ok=True)
    m=read(src/"manifest.json")
    n=m["variables"]
    obj=dec(m["objective"])
    obj.pop(-1,None)
    rows=[(obj,ZERO)]
    allblocks=[]
    for b in m["cones"]:
        hp=[]
        for row in readgz(src/b["file"])["rows"]:
            q=dec(row)
            q.pop(-1,None)
            hp.append(q)
        allblocks.append(hp)
    def entry(hp,i,j):
        if i<j:i,j=j,i
        return hp[i*(i+1)//2+j]
    history=[]
    positive_proofs=[]
    for step in range(n):
        chart,report=reduce_source(rows,n)
        replay(rows,chart)
        seen=set()
        def add(row):
            if row:
                frozen=tuple(sorted(row.items()))
                if frozen not in seen:
                    rows.append((row,ZERO))
                    seen.add(frozen)
        mats=[]
        for hp,b in zip(allblocks,m["cones"]):
            d=b["order"]
            shape=[substitute(row,chart) for row in hp]
            diag=[entry(shape,i,i) for i in range(d)]
            for i,x in enumerate(diag):
                if not x:
                    for j in range(d):add(entry(shape,i,j))
            # Equal diagonal pencils with matching mixed entries expose e_i +/- e_j.
            for i,x in enumerate(diag):
                if not x:continue
                for j in range(i):
                    y=entry(shape,i,j)
                    if not y or not diag[j]:continue
                    for sign in (ONE,-ONE):
                        test=dict(x)
                        plus(test,diag[j],ONE)
                        plus(test,y,sign*2)
                        if not test:
                            for k in range(d):
                                z=dict(entry(shape,i,k))
                                plus(z,entry(shape,j,k),sign)
                                add(z)
            mats.append(shape)
        if not seen:
            forms={}
            uses={}
            normal=[]
            for bi,(shape,b) in enumerate(zip(mats,m["cones"])):
                for i in range(b["order"]):
                    x=entry(shape,i,i)
                    if not x:continue
                    pivot=x[min(x)]
                    if not positive(pivot):pivot=-pivot
                    row={k:v/pivot for k,v in x.items()}
                    key=tuple(sorted(row.items()))
                    if key not in forms:
                        forms[key]=len(normal)
                        normal.append(row)
                    uses.setdefault(forms[key],[]).append((bi,i,pivot))
            cert=positive_relation(normal)
            if cert:
                proof=[]
                for k,v in cert.items():
                    bi,i,pivot=uses[k][0]
                    proof.append([bi,i,(v/pivot).pair()])
                    for index,j,_ in uses[k]:
                        for h in range(m["cones"][index]["order"]):
                            add(entry(mats[index],j,h))
                positive_proofs.append(dict(step=step,weights=proof,earlier_equation_count=len(rows)-len(seen)))
                print("EXACT_POSITIVE_DIAGONAL_EXPOSURE",len(cert),len(seen),flush=True)
        history.append(dict(stage=step,rank=report["rank"],free=report["free"],new_rows=len(seen)))
        print("RECESSION_FACES",history[-1],flush=True)
        if not seen:break
    exposed=[]
    for idx,(b,shape) in enumerate(zip(m["cones"],mats)):
        d=b["order"]
        mat=[[entry(shape,i,j) for j in range(d)] for i in range(d)]
        free,null=kernel([mat])
        keep=[j for j in range(d) if j not in free]
        exposed.append(dict(source=idx,tag=b["tag"],order=d,keep=keep,
                            kernel=[enc(v) for v in null]))
        savegz(dest/f"direction-{idx:03}.json.gz",dict(d=len(keep),
                    rows=[enc(mat[i][j]) for r,i in enumerate(keep) for j in keep[:r+1]]))
    savegz(dest/"chart.json.gz",dict(chart=[enc(v) for v in chart],rows=[[enc(r),c.pair()] for r,c in rows],
            free=[j for j,t in enumerate(chart) if t=={j:ONE}]))
    audit=dict(history=history,positive_diagonal_relation_proofs=positive_proofs,cones=exposed,original_variables=n,free=report["free"],
               objective_slope_exactly_zero=True,homogeneous_rows_replayed=True)
    (dest/"faces.json").write_text(json.dumps(audit,indent=2))
    print("RECESSION_CHART",report["free"],sum(len(b["keep"]) for b in exposed),
          sum(b["order"] for b in exposed),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("model")
    main(HERE/p.parse_args().model)
