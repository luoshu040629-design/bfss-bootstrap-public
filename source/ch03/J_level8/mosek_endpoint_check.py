"""Double precision diagnostic on the same affine cones used by the cluster."""
import json
import math
import os
import sys
import threading
from pathlib import Path
from collections import defaultdict

HERE=Path(__file__).resolve().parent
sys.path.extend(["D:/CodexRuns/bfss-level8-static/python-mosek11",
                 "D:/CodexRuns/bfss-level8-static/python-mosek11/Lib/site-packages",
                 "D:/CodexRuns/bfss-level8-static/python-deps",
                 "D:/CodexRuns/bfss-nonstationary-a1.05-20261118/solver-deps"])
import mosek
import psutil
from prepare_radial import load,algebraic


def guard(done):
    proc=psutil.Process()
    while not done.wait(1):
        if proc.memory_info().rss>3.3*2**30 or psutil.virtual_memory().available<500*2**20:
            print("LOCAL_MEMORY_LIMIT",flush=True)
            os._exit(90)


def main(base):
    meta=load(base/"reduced/manifest.json")
    transform=load(base/"cluster/transform.json")
    ex=transform["variable_exponents"]
    local=base/"diagnostic-mosek"
    local.mkdir(exist_ok=True)
    (local/"transform.json").write_text(json.dumps(transform))
    n=meta["variables"]
    groups=defaultdict(list)
    for k,b in enumerate(transform["blocks"]):
        groups[b["block"]].append((k,b))
    coeff=[[] for _ in range(5)]
    cost=[[] for _ in range(4)]
    stop=threading.Event()
    threading.Thread(target=guard,args=(stop,),daemon=True).start()
    try:
        with mosek.Env() as env,env.Task() as task:
            task.set_Stream(mosek.streamtype.log,lambda x:print(x,end="",flush=True))
            task.putintparam(mosek.iparam.num_threads,2)
            task.appendcons(n)
            task.appendbarvars([len(b["group"]) for b in transform["blocks"]])
            for idx,spec in enumerate(meta["cones"]):
                rows=load(base/"reduced"/spec["file"])["rows"]
                for k,b in groups[idx]:
                    group=b["group"]
                    powers=b["row_exponents"]
                    for i,row in enumerate(group):
                        for j,col in enumerate(group[:i+1]):
                            for h,ab in rows[row*(row+1)//2+col]:
                                val=math.ldexp(float(algebraic(*ab)),powers[i]+powers[j]+(ex[h] if h>=0 else 0))
                                entry=(h,k,i,j,-val) if h>=0 else (k,i,j,val)
                                for arr,t in zip(coeff if h>=0 else cost,entry):arr.append(t)
            task.putbarablocktriplet(*coeff)
            task.putbarcblocktriplet(*cost)
            del coeff,cost
            obj={j:float(algebraic(*a)) for j,a in meta["objective"]}
            for side,sign in [("lower",-1),("upper",1)]:
                rhs=[sign*math.ldexp(obj.get(j,0),ex[j]) for j in range(n)]
                task.putconboundlist(range(n),[mosek.boundkey.fx]*n,rhs,rhs)
                task.putcfix(sign*obj.get(-1,0))
                task.putintparam(mosek.iparam.intpnt_max_iterations,120)
                task.putdouparam(mosek.dparam.intpnt_co_tol_rel_gap,1e-9)
                task.putdouparam(mosek.dparam.intpnt_co_tol_pfeas,1e-10)
                task.putdouparam(mosek.dparam.intpnt_co_tol_dfeas,1e-10)
                term=task.optimize()
                sol=mosek.soltype.itr
                folder=local/side/"out"
                folder.mkdir(parents=True,exist_ok=True)
                stat=str(task.getsolsta(sol))
                p,d=task.getprimalobj(sol),task.getdualobj(sol)
                report=dict(side=side,solver="MOSEK 11.2.4",status=stat,termination=str(term),
                            raw_bound=sign*p,raw_moment=sign*d,signed_gap=p-d)
                print("MOSEK_RESULT",report,flush=True)
                (folder.parent/"solver.json").write_text(json.dumps(report,indent=2))
                (folder/"out.txt").write_text(f"primalObjective = {p};\ndualObjective = {d};\nterminateReason = {stat};\n")
                def vector(name,vs):
                    (folder/name).write_text(str(len(vs))+" 1\n"+"\n".join(format(v,".17g") for v in vs))
                vector("y.txt",task.gety(sol))
                for k,b in enumerate(transform["blocks"]):
                    size=len(b["group"])
                    src=task.getbarxj(sol,k)
                    weights=[(1 if i==j else 2)*src[j*size-j*(j-1)//2+i-j] for i in range(size) for j in range(i+1)]
                    vector(f"x_{k}.txt",weights)
    finally:
        stop.set()


if __name__=="__main__":
    main(HERE/sys.argv[1])
