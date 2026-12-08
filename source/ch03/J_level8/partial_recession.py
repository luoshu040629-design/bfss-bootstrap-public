"""Find an exactly PSD exposing ray with diagonal principal blocks in the current chart."""
import json
import sys
from fractions import Fraction
from build_radial_sdp import read,readgz,savegz
from check_moment_witness import evaluate
from close_exact_dynamics import dec,enc,substitute
from eliminate_graded_kinematics import reduce_source
from fermionic_kinematics import HERE,Q2,ONE,ZERO
from recession_faces import positive


def main(base):
    import numpy as np
    from scipy import sparse
    from scipy.optimize import linprog
    d=base/"recession"
    face=read(d/"faces.json")
    chart=readgz(d/"chart.json.gz")
    free=chart["free"]
    position={v:j for j,v in enumerate(free)}
    diag=[]
    zero=set()
    for k,b in enumerate(face["cones"]):
        data=readgz(d/f"direction-{k:03}.json.gz")
        it=iter(data["rows"])
        for i in range(data["d"]):
            for j in range(i+1):
                row={position[v]:a for v,a in dec(next(it)).items()}
                if i==j:diag.append(row)
                elif row:zero.add(tuple(sorted(row.items())))
    chart0,rank=reduce_source([(dict(row),ZERO) for row in zero],len(free))
    if rank["free"]==0:return False
    rows=[substitute(row,chart0) for row in diag]
    # Repeated diagonals share the same nonnegativity test.
    forms=[dict(k) for k in dict.fromkeys(tuple(sorted(r.items())) for r in rows if r)]
    if not forms:return False
    ids=sorted({j for row in forms for j in row})
    loc={j:k for k,j in enumerate(ids)}
    compact=[{loc[j]:v for j,v in r.items()} for r in forms]
    n,m=len(ids),len(compact)
    ii=[];jj=[];vv=[]
    for i,r in enumerate(compact):
        for j,v in r.items():
            ii.append(i);jj.append(j);vv.append(-float(v))
    A=sparse.coo_matrix((vv,(ii,jj)),shape=(m,n)).tocsr()
    res=linprog(np.r_[np.zeros(n),-np.ones(m)],A_ub=sparse.hstack([A,sparse.eye(m)]),
        b_ub=np.zeros(m),bounds=[(None,None)]*n+[(0,1)]*m,method="highs")
    if not res.success or res.fun>-.5:return False
    z0=[Q2(str(Fraction(str(v)).limit_denominator(10**9))) for v in res.x[:n]]
    inactive={i for i,t in enumerate(res.x[n:]) if t<.5}
    while True:
        chart1,_=reduce_source([(compact[i],ZERO) for i in inactive],n)
        z=[evaluate(row,z0) for row in chart1]
        rejected={i for i,r in enumerate(compact) if positive(-evaluate(r,z))}
        if not rejected:break
        if rejected & inactive:return False
        inactive.update(rejected)
    input0=[ZERO]*len(free)
    for j,v in zip(ids,z):input0[j]=v
    current=[ZERO]*face["original_variables"]
    for j,r in zip(free,chart0):current[j]=evaluate(r,input0)
    ray=[evaluate(dec(r),current) for r in chart["chart"]]
    model=read(base/"reduced/manifest.json")
    obj=dec(model["objective"]);obj.pop(-1,None)
    if evaluate(obj,ray):return False
    cones=[]
    for b,old in zip(model["cones"],face["cones"]):
        packed=[]
        for r in readgz(base/"reduced"/b["file"])["rows"]:
            v=dec(r);v.pop(-1,None);packed.append(evaluate(v,ray))
        def el(i,j):return packed[max(i,j)*(max(i,j)+1)//2+min(i,j)]
        prev=old["keep"]
        if any(el(i,j) for k,i in enumerate(prev) for j in prev[:k]):return False
        if any(positive(-el(i,i)) for i in prev):return False
        keep=[i for i in prev if positive(el(i,i))]
        dropped=set(prev)-set(keep)
        K=[{j:v for j,v in dec(r).items() if j not in dropped} for r in old["kernel"]]
        K.extend({j:ONE} for j in sorted(dropped))
        omitted=sorted(set(range(b["order"]))-set(keep))
        by_pivot={next(j for j in r if j in omitted):r for r in K}
        if set(by_pivot)!=set(omitted):return False
        K=[by_pivot[j] for j in omitted]
        if any(r[j]!=ONE or any(i!=j and i in r for i in omitted) for j,r in zip(omitted,K)):return False
        if any(sum((a*el(i,j) for j,a in r.items()),ZERO) for r in K for i in range(b["order"])):return False
        cones.append(dict(old,keep=keep,kernel=[enc(v) for v in K]))
    ranks=[len(c["keep"]) for c in cones]
    if not sum(ranks):return False
    (d/"pre-partial-faces.json").write_bytes((d/"faces.json").read_bytes())
    savegz(d/"witness.json.gz",dict(exact=[v.pair() for v in ray],ranks=ranks))
    face.update(cones=cones,partial_diagonal_ray=True)
    (d/"faces.json").write_text(json.dumps(face))
    (d/"witness-audit.json").write_text(json.dumps(dict(exact=True,
        source_pencils_verified=len(cones),total_exposed_directions=sum(ranks),
        reduced_objective_variables=len(ray),slope=0,all_source_kernel_relations_exact=True,
        positive_diagonal_quotient_checked_over_exact_field=True)))
    print("EXACT_PARTIAL_RECESSION",sum(ranks),len(cones),flush=True)
    return True


if __name__=="__main__":
    raise SystemExit(0 if main(HERE/sys.argv[1]) else 1)
