"""Prove, over the exact field, a common zero-cost positive recession direction."""
import json
import math
import sys
from fractions import Fraction
from check_moment_witness import interval,ldl,evaluate
from close_exact_dynamics import dec,enc,substitute
from fermionic_kinematics import HERE,Q2,ZERO,ONE,read
from build_radial_sdp import readgz,savegz
from flint import arb,ctx


def propose_mosek(dest,audit,free):
    from mosek_endpoint_check import mosek
    where={j:i for i,j in enumerate(free)}
    coeff=[[] for _ in range(5)]
    cost=[[] for _ in range(4)]
    rhs=[0.0]*len(free)
    dims=[]
    locations=[]
    def numerical(v):return float(v.a)+math.sqrt(2)*float(v.b)
    for s,b in enumerate(audit["cones"]):
        raw=readgz(dest/f"direction-{s:03}.json.gz")
        n=raw["d"]
        if not n:continue
        k=len(dims)
        dims.append(n)
        locations.append(s)
        pos=0
        for i in range(n):
            for j in range(i+1):
                row=dec(raw["rows"][pos])
                pos+=1
                if i==j:
                    for a,v in zip(cost,(k,i,j,-1.0)):a.append(v)
                for h,x in row.items():
                    f=where[h]
                    v=numerical(x)
                    for arr,t in zip(coeff,(f,k,i,j,-v)):arr.append(t)
                    if i==j:rhs[f]-=v
    with mosek.Env() as env,env.Task() as task:
        task.set_Stream(mosek.streamtype.log,lambda x:print(x,end="",flush=True))
        task.putintparam(mosek.iparam.num_threads,2)
        task.appendcons(len(free))
        task.appendbarvars(dims)
        task.putbarablocktriplet(*coeff)
        task.putbarcblocktriplet(*cost)
        task.putconboundlist(range(len(free)),[mosek.boundkey.fx]*len(free),rhs,rhs)
        task.optimize()
        sol=mosek.soltype.itr
        print("DIRECTION_STATUS",task.getsolsta(sol),flush=True)
        if task.getsolsta(sol)==mosek.solsta.dual_infeas_cer:
            payload=[]
            for k,idx in enumerate(locations):
                payload.append(dict(source=idx,keep=audit["cones"][idx]["keep"],packed=list(task.getbarxj(sol,k))))
            savegz(dest/"farkas-proposal.json.gz",payload)
            raise ArithmeticError("Strict recession feasibility failed; saved candidate exposing matrices for exact reconstruction")
        return task.gety(sol)


def propose_cluster(dest,audit,free):
    import clarabel
    import numpy as np
    from scipy import sparse
    lookup={j:i for i,j in enumerate(free)}
    n=len(free)
    I=[];J=[];V=[];rhs=[];blocks=[];indices=[]
    q=np.zeros(n)
    for k,c in enumerate(audit["cones"]):
        d=len(c["keep"])
        if not d:continue
        blocks.append(clarabel.PSDTriangleConeT(d));indices.append(k)
        rows=iter(readgz(dest/f"direction-{k:03}.json.gz")["rows"])
        for i in range(d):
            for j in range(i+1):
                row=len(rhs);rhs.append(-1. if i==j else 0.)
                for t,a in dec(next(rows)).items():
                    h=lookup[t];v=float(a)
                    I.append(row);J.append(h);V.append(-v if i==j else -math.sqrt(2)*v)
                    if i==j:q[h]+=v
    A=sparse.coo_matrix((V,(I,J)),shape=(len(rhs),n)).tocsc()
    settings=clarabel.DefaultSettings()
    settings.max_threads=2
    settings.time_limit=900.
    sol=clarabel.DefaultSolver(sparse.csc_matrix((n,n)),q,A,np.asarray(rhs),blocks,settings).solve()
    print("DIRECTION_PROPOSAL",sol.status,flush=True)
    z=np.asarray(sol.z)
    if np.isfinite(z).all() and np.abs(z).max()>0:
        payload=[];offset=0
        for idx in indices:
            keep=audit["cones"][idx]["keep"];d=len(keep)
            packed=[float(z[offset+i*(i+1)//2+j])/(1 if i==j else math.sqrt(2))
                    for j in range(d) for i in range(j,d)]
            payload.append(dict(source=idx,keep=keep,packed=packed))
            offset+=d*(d+1)//2
        savegz(dest/"farkas-proposal.json.gz",payload)
    if str(sol.status) in ("PrimalInfeasible","AlmostPrimalInfeasible"):
        raise ArithmeticError("Strict ray infeasible in the proposed chart")
    if not np.isfinite(sol.x).all():raise ArithmeticError("Nonfinite direction proposal")
    return sol.x


def main(base):
    dest=base/"recession"
    audit=read(dest/"faces.json")
    chart=readgz(dest/"chart.json.gz")
    free=chart["free"]
    m=read(base/"reduced/manifest.json")
    y=propose_mosek(dest,audit,free) if sys.platform=="win32" else propose_cluster(dest,audit,free)
    z=[ZERO]*m["variables"]
    for j,a in zip(free,y):
        z[j]=Q2(str(Fraction(str(a))))
    witness=[evaluate(dec(r),z) for r in chart["chart"]]
    assert not evaluate({j:v for j,v in dec(m["objective"]).items() if j>=0},witness)
    ctx.prec=512
    checked=[]
    for s,b in enumerate(audit["cones"]):
        rows=readgz(base/"reduced"/m["cones"][s]["file"])["rows"]
        packed=[evaluate({j:v for j,v in dec(r).items() if j>=0},witness) for r in rows]
        d=b["order"]
        def el(i,j):return packed[max(i,j)*(max(i,j)+1)//2+min(i,j)]
        for row in b["kernel"]:
            assert all(sum((el(i,j)*v for j,v in dec(row).items()),ZERO)==ZERO for i in range(d))
        mat=[[interval(el(i,j)) for j in b["keep"]] for i in b["keep"]]
        if not ldl(mat,arb(0)):
            raise ArithmeticError("Direction not proved positive in "+b["tag"])
        checked.append(len(mat))
    savegz(dest/"witness.json.gz",dict(exact=[v.pair() for v in witness],ranks=checked))
    result=dict(exact=True,source_pencils_verified=len(checked),total_exposed_directions=sum(checked),
                slope=0,reduced_objective_variables=m["variables"],all_source_kernel_relations_exact=True,
                strict_on_each_exposed_range_verified_Arb_bits=ctx.prec)
    (dest/"witness-audit.json").write_text(json.dumps(result,indent=2))
    print("EXACT_RECESSION",result,flush=True)


if __name__=="__main__":
    main(HERE/sys.argv[1])
