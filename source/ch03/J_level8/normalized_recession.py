"""Search a trace-one slice of the homogeneous cone and prove the ray on the full pencils."""
import sys
from fractions import Fraction
import numpy as np
from scipy import sparse
from scipy.linalg import qr
from build_radial_sdp import read,readgz
from check_moment_witness import evaluate
from close_exact_dynamics import dec
from dominant_recession import certify
from eliminate_graded_kinematics import reduce_source,replay
from fermionic_kinematics import HERE,ONE,Q2,ZERO,plus


def trace_point(blocks,n):
    matrices=[];trace=np.zeros(n)
    for d,packed in blocks:
        rr=[];cc=[];vv=[]
        for i in range(d):
            for j in range(i+1):
                k=i*(i+1)//2+j
                for h,a in packed[k].items():
                    v=float(a);rr.append(k);cc.append(h);vv.append(v)
                    if i==j:trace[h]+=v
        matrices.append(sparse.coo_matrix((vv,(rr,cc)),shape=(len(packed),n)).tocsr())
    if sys.platform=="win32":
        from mosek_endpoint_check import mosek
        from mosek.fusion import Model,Domain,Expr,Matrix,AccSolutionStatus
        with Model("normalized-homogeneous-ray") as model:
            model.setSolverParam("numThreads",2)
            z=model.variable(n,Domain.unbounded())
            model.constraint(Expr.dot(trace.tolist(),z),Domain.equalsTo(1.))
            for (d,_),mat in zip(blocks,matrices):
                if not d:continue
                ix=[max(i,j)*(max(i,j)+1)//2+min(i,j) for i in range(d) for j in range(d)]
                A=mat[ix].tocoo()
                M=Matrix.sparse(d*d,n,A.row.tolist(),A.col.tolist(),A.data.tolist())
                model.constraint(Expr.reshape(Expr.mul(M,z),d,d),Domain.inPSDCone())
            model.acceptedSolutionStatus(AccSolutionStatus.Anything)
            model.solve()
            print("NORMALIZED_STATUS",model.getProblemStatus(),flush=True)
            point=np.asarray(z.level())
    else:
        import clarabel
        parts=[sparse.csr_matrix(trace[None,:])];cones=[clarabel.ZeroConeT(1)]
        for (d,_),mat in zip(blocks,matrices):
            if d:
                weights=[-1. if i==j else -2.**.5 for i in range(d) for j in range(i+1)]
                parts.append(sparse.diags(weights)@mat);cones.append(clarabel.PSDTriangleConeT(d))
        A=sparse.vstack(parts,format="csc");b=np.zeros(A.shape[0]);b[0]=1.
        settings=clarabel.DefaultSettings();settings.verbose=False;settings.max_threads=2;settings.time_limit=180.
        sol=clarabel.DefaultSolver(sparse.csc_matrix((n,n)),np.zeros(n),A,b,cones,settings).solve()
        print("NORMALIZED_STATUS",sol.status,flush=True);point=np.asarray(sol.x)
    if not np.isfinite(point).all() or abs(trace@point-1.)>.01:return None,matrices
    return point,matrices


def rational(x):
    return Q2(str(Fraction(str(float(x)))))


def propose_kernel(X,tol):
    if not len(X):return []
    values,U=np.linalg.eigh(X)
    U=U[:,values<=tol]
    if not U.shape[1]:return []
    order=qr(U.T,pivoting=True,mode="economic")[2][:U.shape[1]]
    vectors=np.linalg.solve(U[order,:].T,U.T).T
    result=[]
    for u in vectors.T:
        row={}
        for j,x in enumerate(u):
            a=Fraction(float(x)).limit_denominator(32)
            b=Fraction(float(x)/2.**.5).limit_denominator(32)
            ea=abs(float(a)-x);eb=abs(float(b)*2.**.5-x)
            if min(ea,eb)>2e-4:break
            v=Q2(str(a)) if ea<=eb else Q2(0,str(b))
            if v:row[j]=v
        else:
            if row:result.append(row)
    return result


def main(base):
    model=read(base/"reduced/manifest.json");dest=base/"recession"
    original=readgz(dest/"chart.json.gz");face=read(dest/"faces.json")
    free=original["free"];pos={j:i for i,j in enumerate(free)}
    blocks=[]
    for k,c in enumerate(face["cones"]):
        x=readgz(dest/f"direction-{k:03}.json.gz")
        blocks.append((x["d"],[{pos[j]:v for j,v in dec(r).items()} for r in x["rows"]]))
    point,matrices=trace_point(blocks,len(free))
    if point is None:return False
    z=[rational(x) for x in point]
    vals=[]
    for (d,_),mat in zip(blocks,matrices):
        packed=mat@point
        vals.append(np.array([[packed[max(i,j)*(max(i,j)+1)//2+min(i,j)] for j in range(d)] for i in range(d)]))
    scale=max(max(abs(x).max() if x.size else 0 for x in vals),1e-15)
    last=None
    for tol in (1e-9,1e-7,1e-5,1e-4,1e-3):
        equations=set()
        for (d,packed),X in zip(blocks,vals):
            for u in propose_kernel(X,tol*scale):
                for j in range(d):
                    row={}
                    for i,v in u.items():plus(row,packed[max(i,j)*(max(i,j)+1)//2+min(i,j)],v)
                    if row:equations.add(tuple(sorted(row.items())))
        if equations==last:continue
        last=equations
        eq=[(dict(r),ZERO) for r in sorted(equations,key=str)]
        chart,rank=reduce_source(eq,len(free));replay(eq,chart)
        print("NORMALIZED_KERNEL",tol,len(eq),rank["free"],flush=True)
        if not rank["free"]:continue
        compact=[evaluate(row,z) for row in chart]
        coords=[ZERO]*model["variables"]
        for j,v in zip(free,compact):coords[j]=v
        ray=[evaluate(dec(r),coords) for r in original["chart"]]
        if any(ray) and certify(base,model,ray,base/"dominant-proposal"):return True
    return False


if __name__=="__main__":
    sys.exit(0 if main(HERE/sys.argv[1]) else 1)
