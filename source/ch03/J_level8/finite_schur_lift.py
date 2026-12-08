"""Finite primal lifts with dyadic coefficients stored as powers of two."""
import hashlib
import json
import sys
from functools import lru_cache
from build_radial_sdp import read,readgz,savegz
from check_moment_witness import evaluate,interval,ldl
from close_exact_dynamics import dec,substitute
from fermionic_kinematics import HERE,ONE,Q2,ZERO,plus
from flint import arb,ctx


def tri(i,j):
    return max(i,j)*(max(i,j)+1)//2+min(i,j)


@lru_cache(32768)
def size_exponent(v):
    # |a+b sqrt(2)| <= |a|+2|b|. All exponents used for upper bounds are nonnegative.
    def exp(x):
        return int(x.numerator).bit_length()-int(x.denominator).bit_length()+1 if x else 0
    return max(0,exp(v.a),1+exp(v.b))+1


def lower_margin(packed,n):
    if n==0:return 0
    for exponent in (16,32,64,128,256,512,1024,2048,4096,8192):
        with ctx.workprec(max(512,4*exponent+128)):
            mat=[[interval(packed[tri(i,j)]) for j in range(n)] for i in range(n)]
            if ldl(mat,arb(2)**(-exponent)):return exponent
    raise ArithmeticError("No verified positive spectral margin on a required range")


def geometry(parent):
    child=parent/"dual-face"
    cache=parent/"finite-lift-geometry.json"
    if cache.exists():return read(cache)
    m=read(parent/"reduced/manifest.json");cm=read(child/"reduced/manifest.json")
    face=read(parent/"recession/faces.json")
    proof=read(parent/"recession/witness-audit.json")
    rayfile=parent/"recession/witness.json.gz"
    ray=[Q2(*v) for v in readgz(rayfile)["exact"]]
    assert proof["exact"] and len(ray)==m["variables"] and cm["common_kernel_count"]==0
    obj=dec(m["objective"]);obj.pop(-1,None);assert evaluate(obj,ray)==ZERO
    retained=readgz(child/"reduced/joint-map.json.gz")["retained_coordinates"]
    index={j:k for k,j in enumerate(retained)}
    def restrict(row):
        return {index[j] if j>=0 else -1:v for j,v in row.items() if j==-1 or j in index}
    assert restrict(dec(m["objective"]))==dec(cm["objective"])
    children={b["parent"]:v for b,v in zip(read(child/"model.json")["source_blocks"],cm["cones"])}
    kernel_norm=matrix_norm=spectral_exp=0
    for k,(f,b) in enumerate(zip(face["cones"],m["cones"])):
        n=b["order"];K=[dec(v) for v in f["kernel"]];keep=f["keep"]
        omitted=[j for j in range(n) if j not in keep]
        assert f["tag"]==b["tag"] and len(omitted)==len(K)
        for h,u in zip(omitted,K):
            assert u.get(h)==ONE and all(j==h or j not in u for j in omitted)
        rows=[dec(v) for v in readgz(parent/"reduced"/b["file"])["rows"]]
        D=[evaluate(v,ray)-v.get(-1,ZERO) for v in rows]
        for u in K:
            assert all(sum((w*D[tri(i,j)] for j,w in u.items()),ZERO)==ZERO for i in range(n))
        if keep:
            r=lower_margin([D[tri(i,j)] for h,i in enumerate(keep) for j in keep[:h+1]],len(keep))
            spectral_exp=max(spectral_exp,r)
        s=n.bit_length()+max([0]+[size_exponent(v) for u in K for v in u.values()])
        c=max((len(row).bit_length()+max((size_exponent(v) for v in row.values()),default=0) for row in rows),default=0)
        kernel_norm=max(kernel_norm,s)
        matrix_norm=max(matrix_norm,c+n.bit_length()+2*s)
        cb=children.pop(k,None)
        if not K:
            assert cb is None
            continue
        assert cb["tag"]==b["tag"] and cb["order"]==len(K) and cb["keep"]==list(range(len(K)))
        packed=iter(readgz(child/"reduced"/cb["file"])["rows"])
        for h,u in enumerate(K):
            for v in K[:h+1]:
                row={}
                for i,wi in u.items():
                    for j,wj in v.items():plus(row,rows[tri(i,j)],wi*wj)
                assert restrict(row)==dec(next(packed))
        assert next(packed,None) is None
    assert not children
    g=dict(matrix_norm=matrix_norm,basis_norm=kernel_norm,ray_margin=spectral_exp,
           ray_norm=max(size_exponent(v) for v in ray),variables=m["variables"],
           ray_sha256=hashlib.sha256(rayfile.read_bytes()).hexdigest(),
           every_child_pencil_replayed=True,all_ray_kernels_exact=True,parent_cones=len(m["cones"]))
    tmp=cache.with_suffix(".tmp");tmp.write_text(json.dumps(g));tmp.replace(cache)
    return g


def seed(end,witness,side):
    from lift_moment_witness import get_point
    path=end/witness/side;cache=path/"finite-lift-seed.json.gz"
    digest=hashlib.sha256((path/"out/y.txt").read_bytes()).hexdigest()
    if cache.exists():
        old=readgz(cache)
        if old["y_sha256"]==digest:return old
    z=get_point(end,side,None,witness)
    check=read(path/"verified-moment.json")
    m=read(end/"reduced/manifest.json");assert check["y_sha256"]==digest and len(z)==m["variables"]
    margin=0
    for b in m["cones"]:
        packed=[evaluate(dec(row),z) for row in readgz(end/"reduced"/b["file"])["rows"]]
        margin=max(margin,lower_margin(packed,b["order"]))
    out=dict(finite_schur_lift=True,constant_term=[v.pair() for v in z],terms=[],y_sha256=digest,
             terminal=end.relative_to(HERE).as_posix(),witness=witness,side=side,
             objective=evaluate(dec(m["objective"]),z).pair(),norm_exp=max(size_exponent(v) for v in z),
             margin_exp=margin,all_parent_cones_positive=True)
    assert out["objective"]==check["relaxation_objective"]
    savegz(cache,out)
    return out


def lift_to(parent,side,witness,filename):
    root=parent
    while root.name=="dual-face":root=root.parent
    layers=read(root/"cascade.json");end=HERE/layers[-1]["model"]
    point=seed(end,witness,side)
    for h in reversed(layers[:-1]):
        p=HERE/h["model"];target=p/filename
        if target.exists():
            old=readgz(target)
            if old.get("finite_schur_lift") and old["y_sha256"]==point["y_sha256"]:
                point=old
                if p==parent:break
                continue
        g=geometry(p);E=point["margin_exp"];M=g["matrix_norm"]+point["norm_exp"]
        # In the kernel/range basis the core is >=2^-E I and both cross
        # and range offsets have norm <=2^M. Young's inequality bounds the
        # cross term by 2^(-E-1)||u||^2 + 2^(2M+E+1)||v||^2.
        power=g["ray_margin"]+2*M+E+3
        indices=readgz(p/"dual-face/reduced/joint-map.json.gz")["retained_coordinates"]
        coeff=[["0","0"]]*g["variables"]
        for j,v in zip(indices,point["constant_term"]):coeff[j]=v
        point=dict(point,constant_term=coeff,
            terms=[*point["terms"],dict(model=h["model"],power=power,ray_sha256=g["ray_sha256"])],
            norm_exp=max(point["norm_exp"],power+g["ray_norm"])+1,
            margin_exp=E+1+2*g["basis_norm"])
        savegz(target,point)
        if p==parent:break
    print("VERIFIED_FINITE_SCHUR_LIFT",side,len(point["terms"]),point["terms"][-1]["power"],flush=True)


def root_directions(moment):
    rays=[]
    cursor=HERE/moment["terminal"]
    start=seed(cursor,moment["witness"],moment["side"])
    assert start["y_sha256"]==moment["y_sha256"] and start["objective"]==moment["objective"]
    E=start["margin_exp"];P=start["norm_exp"];constant=start["constant_term"]
    for term in moment["terms"]:
        p=HERE/term["model"];g=geometry(p)
        assert cursor==p/"dual-face" and term["ray_sha256"]==g["ray_sha256"]
        assert term["power"]==g["ray_margin"]+2*(P+g["matrix_norm"])+E+3
        P=max(P,term["power"]+g["ray_norm"])+1;E=E+1+2*g["basis_norm"];cursor=p
        idx=readgz(p/"dual-face/reduced/joint-map.json.gz")["retained_coordinates"]
        assert len(idx)==len(constant)
        new=[["0","0"]]*g["variables"]
        for j,v in zip(idx,constant):new[j]=v
        constant=new
        for k,r in enumerate(rays):
            q=[ZERO]*g["variables"]
            for j,v in zip(idx,r):q[j]=v
            rays[k]=q
        f=p/"recession/witness.json.gz"
        assert hashlib.sha256(f.read_bytes()).hexdigest()==g["ray_sha256"]
        rays.append([Q2(*v) for v in readgz(f)["exact"]])
    assert cursor.name!="dual-face" and E==moment["margin_exp"] and P==moment["norm_exp"]
    assert constant==moment["constant_term"]
    return rays


def verify_native_pencils(base,eq,joint):
    """Replay the original affine source and its common kernels for arbitrary reduced coordinates."""
    meta=read(base/"reduced/manifest.json");src=read(base/"model.json")
    cache=base/"native-finite-lift-geometry.json";sha=hashlib.sha256()
    for p in [base/"model.json",base/"reduced/manifest.json",base/"equality-map.json.gz",base/"reduced/joint-map.json.gz",
              *[base/b["file"] for b in src["source_blocks"]],*[base/"reduced"/b["file"] for b in meta["cones"]]]:
        sha.update(hashlib.sha256(p.read_bytes()).digest())
    digest=sha.hexdigest()
    if cache.exists() and read(cache).get("source_sha256")==digest:return
    idx={j:i for i,j in enumerate(joint["retained_coordinates"])}
    chart=[{idx[j] if j>=0 else -1:v for j,v in dec(row).items() if j==-1 or j in idx} for row in eq["map"]]
    for row,c in eq["rows"]:
        residual=substitute(dec(row),chart);plus(residual,{-1:ONE},Q2(*c));assert not residual
    assert substitute(dec(src["source_objective"]),chart)==dec(meta["objective"])
    for b,original in zip(meta["cones"],src["source_blocks"]):
        assert b["tag"]==original["tag"] and b["input"]==original["file"]
        rows=[substitute(dec(row),chart) for row in readgz(base/original["file"])["source"]]
        keep=b["keep"];K=[dec(row) for row in b["proven_common_kernel"]]
        omitted=[j for j in range(b["source_order"]) if j not in keep]
        assert len(K)==len(omitted)
        for j,u in zip(omitted,K):
            assert u.get(j)==ONE and all(h==j or h not in u for h in omitted)
            for i in range(b["source_order"]):
                residual={}
                for h,w in u.items():plus(residual,rows[tri(i,h)],w)
                assert not residual
        packed=[rows[tri(i,j)] for h,i in enumerate(keep) for j in keep[:h+1]]
        assert packed==[dec(row) for row in readgz(base/"reduced"/b["file"])["rows"]]
    assert len(meta["cones"])==len(src["source_blocks"])
    tmp=cache.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(source_sha256=digest,native_pencils=len(meta["cones"]),
        native_equalities=len(eq["rows"]),common_kernels=meta["common_kernel_count"],
        entire_affine_source_replayed=True)))
    tmp.replace(cache)
