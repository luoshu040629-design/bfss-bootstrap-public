"""Reconstruct both witnesses on the original, unscaled time and cone rows."""
import json
import re
import sys
from pathlib import Path

import gmpy2 as g
from flint import arb,ctx
from prepare_radial import algebraic,load,triangle


def vector(path):
    words=path.read_text().split()
    n,m=map(int,words[:2])
    assert len(words)==2+n*m
    return [g.mpfr(v) for v in words[2:]]


def native(row):
    return {j:algebraic(*v) for j,v in row}


def dot(row,point):
    return sum((a*(point[j] if j>=0 else 1) for j,a in row.items()),g.mpfr(0))


def positive(packed,d,shift):
    # Interval LDL with positive pivots certifies the stated shift.
    zero=arb(0)
    L=[[] for _ in range(d)]
    diagonal=[]
    for i in range(d):
        start=i*(i+1)//2
        for j in range(i):
            a=arb(str(packed[start+j]))
            a-=sum((L[i][k]*L[j][k]*diagonal[k] for k in range(j)),zero)
            L[i].append(a/diagonal[j])
        pivot=arb(str(packed[start+i]))+arb(shift)
        pivot-=sum((v*v*b for v,b in zip(L[i],diagonal)),zero)
        if not pivot>0:
            return False
        diagonal.append(pivot)
    return True


def remove_equalities(rows,residual):
    # Keep track of actual multipliers of the unreweighted source equations.
    # Use the same exact pivot positions as the original affine chart.
    from exact_qsqrt2 import Q2,ZERO
    tri={}
    history={}
    for idx,(row,_) in enumerate(rows):
        work={j:Q2(*v) for j,v in row}
        elim=[]
        while work:
            p=min(work)
            v=work.pop(p)
            if p not in tri:
                tri[p]={j:a/v for j,a in work.items()}
                history[p]=(idx,v,elim)
                break
            elim.append((p,v))
            for j,t in tri[p].items():
                a=work.get(j,ZERO)-v*t
                if a:work[j]=a
                else:work.pop(j,None)
    def number(x):
        return algebraic(*x.pair())
    used={}
    for p in sorted(tri):
        v=residual[p]
        used[p]=v
        residual[p]=g.mpfr(0)
        for j,c in tri[p].items():residual[j]-=v*number(c)
    multipliers=[g.mpfr(0)]*len(rows)
    for p in reversed(list(history)):
        idx,leading,elim=history[p]
        value=used[p]/number(leading)
        multipliers[idx]=value
        for other,v in elim:used[other]-=value*number(v)
    return multipliers


def main(run,side):
    from collections import defaultdict
    g.get_context().precision=1280
    ctx.prec=768
    src=run/"input"
    if not src.is_dir() and (run.parent/"model.json").is_file():
        src=run.parent
    m=load(src/"model.json")
    reduced=load(src/"reduced/manifest.json")
    joint=load(src/"reduced/joint-map.json.gz")
    eq=load(src/"equality-map.json.gz")
    tr=load(run/"transform.json")
    out=run/side/"out"
    y=vector(out/"y.txt")
    assert len(y)==len(tr["variable_exponents"])==reduced["variables"]
    z=[g.mpfr(0)]*len(eq["map"])
    for j,v,p in zip(joint["retained_coordinates"],y,tr["variable_exponents"]):
        z[j]=g.mul_2exp(v,p)
    point=[dot(native(row),z) for row in eq["map"]]
    eq_err=max((abs(dot(native(r),point)+algebraic(*c)) for r,c in eq["rows"]),default=g.mpfr(0))
    obj=native(m["source_objective"])
    primal=dot(obj,point)
    sign={"lower":-1,"upper":1}[side]
    constant=sign*obj.get(-1,g.mpfr(0))
    gradient=[sign*obj.get(i,g.mpfr(0)) for i in range(len(point))]
    grouped=defaultdict(list)
    for idx,b in enumerate(tr["blocks"]):grouped[b["block"]].append((idx,b))
    checks=[]
    for idx,cone in enumerate(reduced["cones"]):
        raw=load(src/cone["input"])
        d=raw["d"]
        lag=[g.mpfr(0)]*len(raw["source"])
        for k,part in grouped[idx]:
            weights=vector(out/f"x_{k}.txt")
            group=part["group"]
            ex=dict(zip(group,part["row_exponents"]))
            tri=triangle(group)
            assert len(weights)==len(tri)
            for w,(i,j,_) in zip(weights,tri):
                r,s=cone["keep"][i],cone["keep"][j]
                lag[r*(r+1)//2+s]=g.mul_2exp(w,ex[i]+ex[j])
        mat=[]
        multiplier=[]
        comp=g.mpfr(0)
        at=0
        for i in range(d):
            for j in range(i+1):
                row=native(raw["source"][at])
                v=dot(row,point)
                w=lag[at]
                mat.append(v)
                multiplier.append(w if i==j else w/2)
                comp+=v*w
                if w:
                    for h,a in row.items():
                        if h<0:constant+=w*a
                        else:gradient[h]+=w*a
                at+=1
        checks.append(dict(tag=cone["tag"],moment_PSD=positive(mat,d,"5e-7"),
                      multiplier_PSD=positive(multiplier,d,"5e-7"),complementarity=str(comp)))
    coeff=remove_equalities(eq["rows"],gradient.copy())
    for (row,c),w in zip(eq["rows"],coeff):
        if w:
            constant-=w*algebraic(*c)
            for j,val in row:gradient[j]-=w*algebraic(*val)
    residual=max(map(abs,gradient))
    total=sum(abs(g.mpfr(item["complementarity"])) for item in checks)
    gap=constant-sign*primal
    solver=dict(re.findall(r'(\w+)\s*=\s*([^;\n]+)',(out/"out.txt").read_text()))
    errors=dict(primal_objective_copy=abs(constant-g.mpfr(solver["primalObjective"])),
                dual_objective_copy=abs(sign*primal-g.mpfr(solver["dualObjective"])))
    ok=(eq_err<g.mpfr("1e-8") and residual<g.mpfr("1e-8") and
        total<g.mpfr("5e-7") and abs(gap)<g.mpfr("5e-7") and max(errors.values())<g.mpfr("1e-8")
        and all(b["moment_PSD"] and b["multiplier_PSD"] for b in checks))
    report=dict(side=side,sources=m["sources"],time=m["time"],bound=str(sign*constant),
                feasible_moment_objective=str(primal),signed_gap=str(gap),absolute_gap=str(abs(gap)),
                sum_abs_complementarity=str(total),native_equalities=str(eq_err),
                native_stationarity=str(residual),cones=len(checks),original_equations=len(eq["rows"]),
                checked_unscaled_original_variables=len(point),numerical_optimality_audit_passed=bool(ok),
                strict_algebraic_certificate=False,blocks=checks,
                solver_agreement={k:str(v) for k,v in errors.items()},termination=solver.get("terminateReason"))
    (run/side/"native-audit.json").write_text(json.dumps(report,indent=2))
    print(json.dumps({k:v for k,v in report.items() if k!="blocks"}),flush=True)


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve(),sys.argv[2])
