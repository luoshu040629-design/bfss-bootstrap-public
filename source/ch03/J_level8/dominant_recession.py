"""Search for a further ray by diagonal dominance and certify it in every full pencil."""
import json
import sys
from fractions import Fraction
from build_radial_sdp import read,readgz,savegz
from check_moment_witness import evaluate,interval,ldl
from close_exact_dynamics import dec,enc
from eliminate_graded_kinematics import reduce_source,replay
from fermionic_kinematics import HERE,Q2,ONE,ZERO,plus
from recession_faces import positive
from flint import arb,ctx


def certify(base,model,ray,out):
    obj=dec(model["objective"]);obj.pop(-1,None)
    if evaluate(obj,ray):return False
    cones=[]
    ranks=[]
    with ctx.workprec(768):
        for idx,b in enumerate(model["cones"]):
            vals=[]
            for x in readgz(base/"reduced"/b["file"])["rows"]:
                row=dec(x);row.pop(-1,None)
                vals.append(evaluate(row,ray))
            n=b["order"]
            def entry(i,j):return vals[max(i,j)*(max(i,j)+1)//2+min(i,j)]
            equations=[({j:entry(i,j) for j in range(n) if entry(i,j)},ZERO) for i in range(n)]
            chart,_=reduce_source(equations,n)
            replay(equations,chart)
            free=[j for j,r in enumerate(chart) if r=={j:ONE}]
            keep=[j for j in range(n) if j not in free]
            if not ldl([[interval(entry(i,j)) for j in keep] for i in keep],arb(0)):return False
            K=[{i:r[j] for i,r in enumerate(chart) if j in r} for j in free]
            cones.append(dict(source=idx,tag=b["tag"],order=n,keep=keep,kernel=[enc(r) for r in K]))
            ranks.append(len(keep))
    if not sum(ranks):return False
    out.mkdir(exist_ok=True)
    savegz(out/"witness.json.gz",dict(exact=[v.pair() for v in ray],ranks=ranks))
    (out/"faces.json").write_text(json.dumps(dict(cones=cones,free=None,verified_at_time=model["time"])))
    (out/"witness-audit.json").write_text(json.dumps(dict(exact=True,slope=0,
        source_pencils_verified=len(cones),total_exposed_directions=sum(ranks),
        reduced_objective_variables=len(ray),all_source_kernel_relations_exact=True,
        strict_on_each_exposed_range_verified_Arb_bits=768)))
    print("EXACT_DOMINANT_RAY",sum(ranks),len(cones),flush=True)
    return True


def main(base,out):
    import numpy as np
    from scipy import sparse
    from scipy.optimize import linprog
    d=base/"recession"
    model=read(base/"reduced/manifest.json")
    face=read(d/"faces.json")
    original=readgz(d/"chart.json.gz")
    pos={j:i for i,j in enumerate(original["free"])}
    n=len(pos)
    edges={}
    tests=set()
    for k in range(len(face["cones"])):
        data=readgz(d/f"direction-{k:03}.json.gz")
        diag=[];inc=[{} for _ in range(data["d"])]
        it=iter(data["rows"])
        for i in range(data["d"]):
            for j in range(i+1):
                a={pos[s]:v for s,v in dec(next(it)).items()}
                if i==j:diag.append(a);continue
                if not a:continue
                scale=a[min(a)]
                key=tuple(sorted((s,v/scale) for s,v in a.items()))
                e=edges.setdefault(key,len(edges))
                weight=scale if positive(scale) else -scale
                for row in (inc[i],inc[j]):row[e]=row.get(e,ZERO)+weight
        for row,edge in zip(diag,inc):
            if row or edge:tests.add((tuple(sorted(row.items())),tuple(sorted(edge.items()))))
    E=len(edges);tests=sorted(tests,key=str)
    if not tests:return False
    diagonal_rows=list(dict.fromkeys(k for k,_ in tests if k))
    total=n+E+len(diagonal_rows)
    I=[];J=[];V=[];num=0
    def put(col,val):
        I.append(num);J.append(col);V.append(val)
    for row,e in edges.items():
        for sign in (-1,1):
            for col,q in row:put(col,sign*float(q))
            put(n+e,-1.);num+=1
    for row,edges_in_row in tests:
        for col,q in row:put(col,-float(q))
        for e,q in edges_in_row:put(n+e,float(q))
        num+=1
    for j,row in enumerate(diagonal_rows):
        for col,q in row:put(col,-float(q))
        put(n+E+j,1.);num+=1
    A=sparse.coo_matrix((V,(I,J)),shape=(num,total)).tocsr()
    print("DOMINANT_LP",n,E,len(tests),len(diagonal_rows),flush=True)
    if sys.platform=="win32":
        from mosek_endpoint_check import mosek
        with mosek.Env() as env,env.Task() as task:
            task.putintparam(mosek.iparam.num_threads,2)
            task.putintparam(mosek.iparam.intpnt_basis,mosek.basindtype.never)
            task.appendvars(total);task.appendcons(num)
            task.putvarboundlistconst(range(n),mosek.boundkey.fr,0.,0.)
            task.putvarboundlistconst(range(n,n+E),mosek.boundkey.lo,0.,0.)
            task.putvarboundlistconst(range(n+E,total),mosek.boundkey.ra,0.,1.)
            task.putconboundlistconst(range(num),mosek.boundkey.up,0.,0.)
            task.putclist(range(n+E,total),[-1.]*len(diagonal_rows))
            coo=A.tocoo();task.putaijlist(coo.row,coo.col,coo.data)
            task.optimize()
            point=np.asarray(task.getxx(mosek.soltype.itr))
    else:
        res=linprog(np.r_[np.zeros(n+E),-np.ones(len(diagonal_rows))],A_ub=A,b_ub=np.zeros(num),
                 bounds=[(None,None)]*n+[(0,None)]*E+[(0,1)]*len(diagonal_rows),method="highs-ipm")
        if not res.success:print(res.message,flush=True);return False
        point=res.x
    if not np.isfinite(point).all() or sum(point[n+E:])<.5:return False
    z0=[Q2(str(Fraction(str(v)))) for v in point[:n]]
    forms=list(map(dict,edges))
    edge_values=[evaluate(r,z0) for r in forms]
    zero=set()
    slack_rows=[]
    for row,items in tests:
        slack=dict(row)
        for e,w in items:
            sign=1 if positive(edge_values[e]) else -1
            plus(slack,forms[e],-w*sign)
        slack_rows.append(slack)
    for tol in (1e-9,1e-7,1e-5):
        for row,v in [(r,evaluate(r,z0)) for r in slack_rows]+list(zip(forms,edge_values)):
            scale=sum(abs(float(q)*point[j]) for j,q in row.items())
            if row and abs(float(v))<=tol*max(1,scale):zero.add(tuple(sorted(row.items())))
        eq=[(dict(row),ZERO) for row in zero]
        chart,_=reduce_source(eq,n)
        z=[evaluate(row,z0) for row in chart]
        current=[ZERO]*model["variables"]
        for j,col in pos.items():current[j]=z[col]
        ray=[evaluate(dec(row),current) for row in original["chart"]]
        if any(ray) and certify(base,model,ray,out):return True
    return False


if __name__=="__main__":
    base=HERE/sys.argv[1]
    if main(base,base/"dominant-proposal"):sys.exit(0)
    from normalized_recession import main as normalized_ray
    sys.exit(0 if normalized_ray(base) else 1)
