"""Verify Bernstein degree elevation and certify higher-degree bounds on the native SDP."""
import argparse
import json
import os
import re
import shutil
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path

from build_radial_sdp import combination, savegz
from close_exact_dynamics import dec, enc, readgz, substitute
from fermionic_kinematics import ONE, ZERO, Q2, accumulate, plus, read


def node_tag(tag):
    if tag.startswith(("path-","radius-square-")):
        parent, node=tag.rsplit("-",1)
        return parent, int(node)
    return tag,None


def quadratic_spaces(base):
    home=base.parent
    if os.name=="nt":
        home=Path("\\\\?\\"+str(home.resolve()))
    layers=[base] if os.environ.get("BFSS_COMMON_KERNELS_ONLY") == "1" else [home/v["model"] for v in read(base/"cascade.json")]
    first=read(layers[0]/"reduced/manifest.json")["cones"]
    spaces={v["tag"]:[{j:ONE} for j in v["keep"]] for v in first}
    for parent, child in zip(layers,layers[1:]):
        faces=read(parent/"recession/faces.json")["cones"]
        desc=read(child/"model.json")["source_blocks"]
        compact=read(child/"reduced/manifest.json")["cones"]
        new={}
        for v,c in zip(desc,compact,strict=True):
            face=faces[v["parent"]]
            tag=v["tag"]
            assert tag==face["tag"]==c["tag"]
            new[tag]=[substitute(dec(face["kernel"][j]),spaces[tag]) for j in c["keep"]]
        spaces=new
    return spaces


def independent(rows):
    pivots={}
    for raw in rows:
        row=dict(raw)
        while row:
            j=min(row)
            a=row[j]
            if j not in pivots:
                pivots[j]={i:v/a for i,v in row.items()}
                break
            plus(row,pivots[j],-a)
    return list(pivots.values())


def project(rows, basis):
    out=[]
    for i,v in enumerate(basis):
        for w in basis[:i+1]:
            r={}
            for j,a in v.items():
                for k,b in w.items():
                    h=max(j,k);l=min(j,k)
                    plus(r,rows[h*(h+1)//2+l],a*b)
            out.append(r)
    return out


def verify_elevation(old,full,l):
    lower=read(old/"model.json"); higher=read(full/"model.json")
    assert lower["case"]==higher["case"] and lower["time"]==higher["time"] and lower["sources"]==higher["sources"]
    p=lower.get("time_test_degree",2);d=higher["time_test_degree"]
    assert d>p
    r=lower["closed_differential_rows"]
    assert r==higher["closed_differential_rows"]
    eq_old,eq_new=[readgz(path/"equality-map.json.gz") for path in (old,full)]
    ix={j:i for i,j in enumerate(eq_new["used_ids"])}
    weights=[[(i,Q2(str(Fraction((p+1)*comb(p,k)*comb(d-p,i-k),(d+1)*comb(d,i)))))
              for i in range(k,k+d-p+1)] for k in range(p+1)]
    assert all(sum((v for i,v in row),ZERO)==ONE for row in weights)
    def elevate(j):
        if j>=(p+1)*l:return {ix[j+(d-p)*l]:ONE}
        k,c=divmod(j,l)
        return {ix[i*l+c]:w for i,w in weights[k]}
    elevation=[elevate(j) for j in eq_old["used_ids"]]
    assert substitute(dec(lower["source_objective"]),elevation)==dec(higher["source_objective"])
    indices=[d*(j//p)+j%p if j<p*r else j+(d-p)*r for j in range(len(eq_old["rows"]))]
    for (row,c),i in zip(eq_old["rows"],indices,strict=True):
        source,constant=eq_new["rows"][i]
        assert c==constant and substitute(dec(row),elevation)==dec(source)
    cones={b["tag"]:b for b in higher["source_blocks"]}
    @lru_cache(maxsize=24)
    def source_rows(tag):
        return [dec(row) for row in readgz(full/cones[tag]["file"])["source"]]
    for b in lower["source_blocks"]:
        family,k=node_tag(b["tag"])
        terms=[(ONE,b["tag"])] if k is None else [(w,f"{family}-{i}") for i,w in weights[k]]
        oldrows=readgz(old/b["file"])["source"]
        mapped=[{} for row in oldrows]
        for w,tag in terms:
            rows=source_rows(tag)
            for acc,row in zip(mapped,rows,strict=True):
                plus(acc,row,w)
        assert all(substitute(dec(row),elevation)==acc for row,acc in zip(oldrows,mapped,strict=True))
    return dict(time=higher["time"],sources=higher["sources"],old_degree=p,degree=d,old_weak_rows=p*r,
                new_weak_rows=d*r,old_PSD_pencils=len(lower["source_blocks"]),new_PSD_pencils=len(cones),
                old_objective_equalities_and_all_pencils_replayed=True)


def projected_coordinates(projected, objective, equality_map, degree, closed, destination):
    """Choose independent pencil entries as coordinates before eliminating unobserved moments."""
    grads={tuple(sorted((i,a) for i,a in row.items() if i>=0))
           for block in projected for row in block}
    grads.add(tuple(sorted((i,a) for i,a in objective.items() if i>=0)))
    basis={}
    for entries in sorted(grads,key=lambda row:(len(row),tuple(i for i,_ in row))):
        work=dict(entries)
        while work:
            j=min(work);a=work.pop(j)
            if j not in basis:
                basis[j]={i:v/a for i,v in work.items()}
                break
            plus(work,basis[j],-a)
    def coordinates(row):
        work=dict(row);out={}
        while work:
            j=min(work);a=work.pop(j)
            out[j]=a
            if j in basis:plus(work,basis[j],-a)
        return out
    # Equivalent Bernstein test functions B_0,...,B_{d-1} form a basis
    # modulo constants. The constant-test identity is built into the endpoint.
    native=[dec(row) | ({-1:Q2(*c)} if Q2(*c) else {}) for row,c in equality_map["rows"]]
    weak=[]
    for start in range(0,degree*closed,degree):
        for i in range(degree):
            weak.append(combination(*[(Q2(comb(degree,i)*comb(degree-i,m-i)*(-1)**(m-i)),native[start+m-1])
                                      for m in range(max(1,i),degree+1)]))
    weak.extend(native[degree*closed:])
    hidden={};visible=[]
    for row in weak:
        work=coordinates(row)
        while True:
            j=min((j for j in work if j>=0 and j not in basis),default=None)
            if j is None:
                if work:visible.append(work)
                break
            a=work.pop(j)
            if j not in hidden:
                hidden[j]={i:v/a for i,v in work.items()}
                break
            plus(work,hidden[j],-a)
    # Complete pivoting within each independent remaining row avoids tiny
    # pivots. Each pivot may use only later pivots or final free coordinates.
    pivots={}
    for row in sorted(visible,key=len):
        work=dict(row)
        for j,tail in pivots.items():
            if j in work:plus(work,tail,-work.pop(j))
        cols=[j for j in work if j>=0]
        if not cols:
            assert not work
            continue
        j=max(cols,key=lambda j:abs(float(work[j])))
        a=work.pop(j)
        pivots[j]={i:v/a for i,v in work.items()}
    chart={j:{j:ONE} for j in basis if j not in pivots}
    for j,tail in reversed(pivots.items()):
        chart[j]={i:-v for i,v in substitute(tail,chart).items()}
    assert all(not substitute(row,chart) for row in visible)
    # Lift any point in these coordinates, including arbitrary unobserved free
    # moments, back to the original variables used by the native pencils.
    n=len(equality_map["used_ids"])
    mixed=dict(chart)
    mixed.update({j:{j:ONE} for j in range(n) if j not in basis and j not in hidden})
    for j in sorted(hidden,reverse=True):
        mixed[j]={i:-v for i,v in substitute(hidden[j],mixed).items()}
    lift=[None]*n
    for j in reversed(range(n)):
        lift[j]=dict(mixed[j])
        for k,v in basis.get(j,{}).items():plus(lift[j],lift[k],-v)
    assert all(not substitute(row,lift) for row in native)
    equality_map["map"]=[enc(row) for row in lift]
    savegz(destination,equality_map)
    print("PROJECTED_COORDINATES",len(basis),len(hidden),len(pivots),len(basis)-len(pivots),flush=True)
    def quotient(row):
        raw=coordinates(row)
        assert all(j in chart or j==-1 for j in raw)
        return substitute(raw,chart)
    return quotient


def build(old,full,previous=None):
    model=read(full/"model.json")
    l=read(old.parent/"closed-dynamics/audit.json")["independent_state_values"]
    report=verify_elevation(previous or old,full,l)
    oldspaces=quadratic_spaces(old)
    groups={}
    for tag,V in oldspaces.items():
        group,_=node_tag(tag)
        groups.setdefault(group,[]).extend(V)
    bases={tag:independent(rows) for tag,rows in groups.items()}
    dest=full/"outer";dest.mkdir(exist_ok=True)
    blocks=model["source_blocks"]
    model=dict(model,source_blocks=[])
    deferred=model.pop("quotient_pencils_deferred",False)
    if not deferred:shutil.copyfile(full/"equality-map.json.gz",dest/"equality-map.json.gz")
    maps={}
    projected=[]
    for b in blocks:
        tag=b["tag"];group,_=node_tag(tag)
        if group not in bases:continue
        V=bases[group]
        rows=readgz(full/b["file"])
        assert all(0<=j<b["d"] for row in V for j in row)
        filename=f"pencil-{len(maps):03}.json.gz"
        raw=project([dec(z) for z in rows["source"]],V)
        if deferred:projected.append(raw)
        else:
            reduced=project([dec(z) for z in rows["rows"]],V)
            savegz(dest/filename,dict(d=len(V),source=[enc(r) for r in raw],rows=[enc(r) for r in reduced]))
        maps[tag]=[enc(v) for v in V]
        model["source_blocks"].append(dict(tag=tag,d=len(V),file=filename))
    if deferred:
        quotient=projected_coordinates(projected,dec(model["source_objective"]),
                    readgz(full/"equality-map.json.gz"),model["time_test_degree"],model["closed_differential_rows"],
                    dest/"equality-map.json.gz")
        model["objective"]=enc(quotient(dec(model["source_objective"])))
        model["projected_coordinate_chart"]=True
        for b,raw in zip(model["source_blocks"],projected,strict=True):
            savegz(dest/b["file"],dict(d=b["d"],source=[enc(r) for r in raw],rows=[enc(quotient(r)) for r in raw]))
    (dest/"model.json").write_text(json.dumps(model))
    savegz(dest/"congruences.json.gz",maps)
    report["outer_pencils"]=len(maps)
    (full/"degree-elevation.json").write_text(json.dumps(report,indent=2))
    print("EXACT_ELEVATION",report,flush=True)


def certify(old, full, output, witness="diagnostic-mosek"):
    from check_moment_witness import interval,ldl
    from flint import arb,ctx
    from verify_original_bound import original_multipliers,underlying
    ctx.prec=768
    out=full/"outer"
    src=read(full/"model.json")
    red=read(out/"reduced/manifest.json")
    eq=readgz(full/"equality-map.json.gz")
    tr=read(out/witness/"transform.json")
    maps={k:[dec(row) for row in rows] for k,rows in readgz(out/"congruences.json.gz").items()}
    assert tr==read(out/"cluster/transform.json")
    result=read(full/"degree-elevation.json")
    degree=src["time_test_degree"]
    result["method"]=f"One-sided exact dual certificates pulled back by congruence onto the full degree-{degree} native cones."
    result["case"]=src["case"]
    result["initial_radius"]=str(Fraction(src["case"]["reference_radius"])*Fraction(src["case"]["dilation"])**2)
    result["native_equality_rank"]=src["exact_equality_rank"]
    inner={};outer={}
    for side,sign in (("lower",-1),("upper",1)):
        cert=readgz(out/witness/side/"stationary-functional.json.gz")
        assert cert["positive_definite"]
        weights=iter(Q2(*v) for v in cert["weights"])
        mats=[{} for block in red["cones"]]
        for part in tr["blocks"]:
            ids=part["group"];M=[[ZERO]*len(ids) for k in ids]
            for i,r in enumerate(ids):
                for j,c in enumerate(ids[:i+1]):
                    v=next(weights)/(ONE if i==j else Q2(2))
                    M[i][j]=M[j][i]=v
                    if v:mats[part["block"]][r,c]=v
            assert ldl([[interval(v) for v in row] for row in M],arb(0))
        assert next(weights,None) is None
        projected={b["tag"]:Y for b,Y in zip(red["cones"],underlying(out,mats),strict=True)}
        grad={j:v*sign for j,v in dec(src["source_objective"]).items()}
        for block in src["source_blocks"]:
            tag=block["tag"]
            if tag not in projected:continue
            V=maps[tag]
            C={}
            for (i,j),v in projected[tag].items():
                for s,t in ([(i,j)] if i==j else [(i,j),(j,i)]):
                    for r,w in V[s].items():
                        for c,z in V[t].items():
                            if r>=c:accumulate(C,(r,c),v*w*z)
            orig=readgz(full/block["file"])["source"]
            for (r,c),v in C.items():
                plus(grad,dec(orig[r*(r+1)//2+c]),v if r==c else 2*v)
        const=grad.pop(-1,ZERO)
        multipliers=original_multipliers(eq["rows"],grad)
        bound=sign*(const-sum((w*Q2(*eq["rows"][i][1]) for i,w in multipliers.items()),ZERO))
        assert bound==Q2(*cert["bound"])
        oldproof=read(old/f"audited-{side}.json")
        assert oldproof["original_moment_cones_PSD"] and oldproof["numerical_optimality_audit_passed"]
        feasible=Q2(*oldproof["feasible_moment_Qsqrt2"])
        assert interval((feasible-bound)*sign)>0
        inner[side]=feasible;outer[side]=bound
        prefix="cubic" if degree==3 else f"degree{degree}"
        result[side]={f"{prefix}_outer_Qsqrt2":bound.pair(),f"{prefix}_outer_display":interval(bound).str(24)}
        result[side].update(quadratic_bound=oldproof["bound"],quadratic_attained=oldproof["feasible_moment"],
                         inward_shift_at_least=interval((feasible-bound)*sign).str(24),native_zero_stationarity=True,
                         PSD_verified_by_congruence=True,source_equality_count=len(eq["rows"]))
        mosek=read(out/"diagnostic-mosek"/side/"solver.json")
        solver=mosek
        if witness=="high-precision":
            folder=out/("cluster-"+side)
            config=read(folder/"configuration.json")
            receipt=read(folder/"submission.json")
            status=read(folder/"status.json")
            assert config["run_id"]==receipt["run_id"]==status["run_id"]
            assert config["archive_sha256"]==receipt["archive_SHA256"]
            assert config["sides"]==[side] and config["sources"]==src["sources"] and config["time"]==src["time"]
            report=status["sample-results"][side]
            assert report["numerical_optimality_audit_passed"] and status["result"]["requested_optimality_audits_passed"]
            output_text=(out/witness/side/"out/out.txt").read_text()
            fields=dict(re.findall(r'(\w+)\s*=\s*([^;\n]+)',output_text))
            with localcontext() as context:
                context.prec=360
                primal,dual=[Decimal(fields[k]) for k in ("primalObjective","dualObjective")]
                solver=dict(solver="SDPB",precision_bits=config["bits"],target=config["target"],
                        job_id=receipt["job_id"],run_id=receipt["run_id"],archive_sha256=config["archive_sha256"],
                        start="MOSEK",termination=fields["terminateReason"].strip(),
                        raw_bound=str(sign*primal),raw_moment=str(sign*dual),absolute_gap=str(abs(primal-dual)))
                for key in ("primalError","dualError","dualityGap"):
                    if key in fields:solver[key]=fields[key]
            result[side]["projected_numerical_audit"]=report
            result[side]["mosek_comparison"]=mosek
            point=out/witness/side/"verified-moment.json"
            if point.is_file():
                proof=read(point)
                import hashlib
                assert proof["y_sha256"]==hashlib.sha256((point.parent/"out/y.txt").read_bytes()).hexdigest()
                assert proof["exact_algebraic_point"] and proof["strictly_feasible_on_reduced_matrices"]
                gap=sign*(bound-Q2(*proof["relaxation_objective"]))
                assert interval(gap)>=0
                result[side]["certified_projected_gap"]=interval(gap).str(28)
        result[side]["projected_solver"]=solver
        result[side]["distance_to_projected_numerical_moment"]=abs(float(interval(bound))-float(solver["raw_moment"]))
    fraction=ONE-(outer["upper"]-outer["lower"])/(inner["upper"]-inner["lower"])
    result["relative_width_reduction_at_least"]=interval(fraction).str(24)
    result["source_model"]=str(full)
    result["dual_witness"]=str(out/witness)
    result["full_degree_primal_optimality_verified"]=False
    output.write_text(json.dumps(result,indent=2))
    print("CERTIFIED",interval(outer["lower"]).str(24),interval(outer["upper"]).str(24),result["relative_width_reduction_at_least"])


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("quadratic",type=Path);ap.add_argument("cubic",type=Path)
    ap.add_argument("--certify",type=Path)
    ap.add_argument("--verify-from",type=Path)
    ap.add_argument("--witness",default="diagnostic-mosek")
    args=ap.parse_args()
    if args.certify:certify(args.quadratic.resolve(),args.cubic.resolve(),args.certify,args.witness)
    else:build(args.quadratic.resolve(),args.cubic.resolve(),args.verify_from)
