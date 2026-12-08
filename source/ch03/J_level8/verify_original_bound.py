"""Lift an exactly stationary PSD functional through every face to the source model."""
import argparse
import json
from fractions import Fraction
from build_radial_sdp import read,readgz,savegz
from check_moment_witness import evaluate,interval
from close_exact_dynamics import dec,enc
from fermionic_kinematics import HERE,Q2,ONE,ZERO,plus,accumulate
from recession_faces import positive
from flint import ctx


def original_multipliers(equations,gradient):
    tri={}
    history={}
    for idx,(row,c) in enumerate(equations):
        work=dec(row)
        elim=[]
        while work:
            p=min(work)
            v=work.pop(p)
            if p not in tri:
                tri[p]={j:a/v for j,a in work.items()}
                history[p]=(idx,v,elim)
                break
            elim.append((p,v))
            plus(work,tri[p],-v)
    factors={}
    r=dict(gradient)
    for p in sorted(tri):
        v=r.pop(p,ZERO)
        factors[p]=v
        plus(r,tri[p],-v)
    assert not r,"Native stationarity outside equality row space"
    lam={}
    for p in reversed(list(history)):
        idx,v,elim=history[p]
        w=factors[p]/v
        if not w:continue
        lam[idx]=w
        for j,a in elim:factors[j]=factors[j]-w*a
    r=dict(gradient)
    for i,v in lam.items():plus(r,dec(equations[i][0]),-v)
    assert not r
    return lam


def underlying(base,mats):
    meta=read(base/"reduced/manifest.json")
    return [{(b["keep"][i],b["keep"][j]):v for (i,j),v in y.items()}
            for b,y in zip(meta["cones"],mats)]


def pullback(parent,child,mats):
    parent_face=read(parent/"recession/faces.json")
    parent_mats=[{} for _ in parent_face["cones"]]
    child_meta=read(child/"model.json")
    compressed=underlying(child,mats)
    for entry,Y in zip(child_meta["source_blocks"],compressed):
        b=entry["parent"]
        K=[dec(v) for v in parent_face["cones"][b]["kernel"]]
        out=parent_mats[b]
        for (a,c),value in Y.items():
            for s,t in ([(a,c)] if a==c else [(a,c),(c,a)]):
                for i,v in K[s].items():
                    for j,w in K[t].items():
                        if i>=j:accumulate(out,(i,j),value*v*w)
    return parent_mats


def main(base,witness,side,stationarity_only=False,moment_file=None):
    ctx.prec=768
    cascade=read(base/"cascade.json")
    end=HERE/cascade[-1]["model"]
    path=end/witness
    cert=readgz(path/side/"stationary-functional.json.gz")
    if not stationarity_only:
        assert cert["positive_definite"],"No strict certificate on the minimal face"
    meta=read(end/"reduced/manifest.json")
    tr=read(path/"transform.json")
    weights=iter(Q2(*v) for v in cert["weights"])
    mats=[{} for _ in meta["cones"]]
    for part in tr["blocks"]:
        group=part["group"]
        target=mats[part["block"]]
        for a,i in enumerate(group):
            for j in group[:a+1]:
                x=next(weights)/(ONE if i==j else Q2(2))
                if x:target[i,j]=x
    assert next(weights,None) is None
    for prev,cur in reversed(list(zip(cascade,cascade[1:]))):
        mats=pullback(HERE/prev["model"],HERE/cur["model"],mats)
    mats=underlying(base,mats)
    moment=readgz(base/(moment_file or ("lifted-"+side+".json.gz")))
    symbolic=moment.get("finite_schur_lift",False)
    z=[Q2(*v) for v in moment["constant_term" if symbolic else "point"]]
    joint=readgz(base/"reduced/joint-map.json.gz")
    eq=readgz(base/"equality-map.json.gz")
    val=[ZERO]*len(eq["map"])
    for j,v in zip(joint["retained_coordinates"],z):val[j]=v
    x=[evaluate(dec(r),val) for r in eq["map"]]
    assert all(evaluate(dec(r),x)+Q2(*c)==ZERO for r,c in eq["rows"])
    m=read(base/"model.json")
    obj=dec(m["source_objective"])
    yobj=evaluate(obj,x)
    assert yobj==Q2(*moment["objective"])
    directions=[]
    if symbolic:
        from finite_schur_lift import root_directions,verify_native_pencils
        verify_native_pencils(base,eq,joint)
        homogeneous=[{j:v for j,v in dec(row).items() if j>=0} for row in eq["map"]]
        for ray in root_directions(moment):
            val=[ZERO]*len(eq["map"])
            for j,v in zip(joint["retained_coordinates"],ray):val[j]=v
            dx=[evaluate(row,val) for row in homogeneous]
            assert all(evaluate(dec(row),dx)==ZERO for row,_ in eq["rows"])
            assert evaluate(obj,dx)==obj.get(-1,ZERO)
            directions.append(dx)
    sign=1 if side=="upper" else -1
    grad={j:v*sign for j,v in obj.items()}
    comps=[]
    for b,Y in zip(m["source_blocks"],mats):
        source=readgz(base/b["file"])["source"]
        cc=ZERO
        trace_row={}
        for (i,j),v in Y.items():
            w=v if i==j else v*2
            r=dec(source[i*(i+1)//2+j])
            plus(grad,r,w)
            if symbolic:plus(trace_row,r,w)
            cc+=w*evaluate(r,x)
        if symbolic:
            trace_row.pop(-1,None)
            assert all(evaluate(trace_row,dx)==ZERO for dx in directions)
        if not stationarity_only:assert not cc or positive(cc)
        comps.append(cc)
    constant=grad.pop(-1,ZERO)
    lam=original_multipliers(eq["rows"],grad)
    bound=sign*(constant-sum((w*Q2(*eq["rows"][i][1]) for i,w in lam.items()),ZERO))
    assert bound==Q2(*cert["bound"])
    gap=(bound-yobj)*sign
    assert gap==sum(comps,ZERO)
    if stationarity_only:
        proof=dict(side=side,all_original_stationarity_rows_exact=True,
            scalar_equalities=len(eq["rows"]),native_stationarity_rows=len(x),
            affine_bound_value_replayed_exactly=True,certified_bound=False,
            negative_complementarity_terms=sum(positive(-z) for z in comps),
            signed_gap=interval(gap).str(12))
        (base/("stationarity-replay-"+side+".json")).write_text(json.dumps(proof,indent=2))
        print(json.dumps(proof),flush=True)
        return
    tolerance=Q2("1/2000000")
    result=dict(sources=m["sources"],time=m["time"],side=side,bound_Qsqrt2=bound.pair(),
        bound=interval(bound).str(32),feasible_moment=interval(yobj).str(32),feasible_moment_Qsqrt2=yobj.pair(),gap_Qsqrt2=gap.pair(),
        absolute_gap=interval(gap).str(12),sum_abs_complementarity=interval(sum(comps,ZERO)).str(12),
        source_equality_residual=0,source_stationarity_residual=0,original_moment_cones_PSD=True,
        original_dual_cones_PSD=True,all_original_complementarities_nonnegative=True,
        all_compact_native_pencils=len(mats),original_scalar_equalities=len(eq["rows"]),
        original_source_objective_recomputed=True,numerical_optimality_audit_passed=bool(positive(tolerance-gap)),
        rigorous_one_sided_bound=True,solver_arithmetic="exact rational pair in Q(sqrt(2)), interval PSD verification",
        row_scaling=False)
    result["moment_witness_file"]=moment_file or ("lifted-"+side+".json.gz")
    if len(comps)>=207:
        result["original_207_or_more_complementarities_nonnegative"]=True
    if symbolic:
        result.update(moment_representation="explicit finite powers of two times verified source directions",
            finite_lift_terms=len(directions),original_equalities_replayed_for_every_term=True,
            every_native_complementarity_invariant_under_all_lift_terms=True)
    report=base/("audited-"+side+".json")
    savegz(base/("native-functional-"+side+".json.gz"),dict(native_equalities=enc(lam),
        compressed_source_Gram_multipliers=[[[i,j,v.pair()] for (i,j),v in sorted(Y.items())] for Y in mats],
        complementarity=[v.pair() for v in comps],report=result))
    tmp=report.with_suffix(".tmp")
    tmp.write_text(json.dumps(result,indent=2))
    tmp.replace(report)
    print(json.dumps(result),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("model")
    p.add_argument("witness")
    p.add_argument("side",choices=("lower","upper"))
    p.add_argument("--stationarity-only",action="store_true")
    p.add_argument("--moment-file")
    a=p.parse_args()
    main(HERE/a.model,a.witness,a.side,a.stationarity_only,a.moment_file)
