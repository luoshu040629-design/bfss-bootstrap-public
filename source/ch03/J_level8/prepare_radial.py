"""Encode a degree-zero SDP directly from exact sparse algebraic coefficients."""
import gzip
import json
import math
import os
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import gmpy2 as g

def load(path):
    if path.exists() and path.suffix==".gz":
        with gzip.open(path,"rt") as f:
            return json.load(f)
    if path.suffix==".gz":
        path=path.with_suffix("")
    return json.loads(path.read_text())


@lru_cache(maxsize=30000)
def algebraic(a,b):
    return g.mpfr(g.mpq(a)) + g.sqrt(g.mpfr(2))*g.mpfr(g.mpq(b))


def parts(d,rows):
    neighbors=[set() for _ in range(d)]
    for i in range(d):
        for j in range(i):
            if rows[i*(i+1)//2+j]:
                neighbors[i].add(j)
                neighbors[j].add(i)
    remaining=set(range(d))
    while remaining:
        start=min(remaining)
        todo=[start]
        group={start}
        while todo:
            for j in neighbors[todo.pop()]-group:
                group.add(j)
                todo.append(j)
        remaining-=group
        yield sorted(group)


def triangle(indices):
    return [(i,j,i*(i+1)//2+j) for r,i in enumerate(indices) for j in indices[:r+1]]


def main(run,plan_only=False):
    g.get_context().precision=1280
    src=(run/"reduced") if plan_only else (run/"input/reduced")
    m=load(src/"manifest.json")
    n=m["variables"]
    plan=[]
    col=[0.0]*n
    sparse=[]
    for k,b in enumerate(m["cones"]):
        # SORT_SPARSE_INDICES_FOR_SERIALIZATION: preserve all coefficients.
        rows=[sorted(row,key=lambda item:item[0]) for row in load(src/b["file"])["rows"]]
        assert all(len({j for j,v in row})==len(row) for row in rows)
        sparse.append(rows)
        for row in rows:
            for h,(a,v) in row:
                if h>=0:
                    col[h]=max(col[h],abs(float(algebraic(a,v))))
    def power(size):
        return max(-40,min(40,round(-math.log2(size)))) if size else 0
    powers=[power(v) for v in col]
    folder=run/"lower/sdp"
    upper=run/"upper/sdp"
    if not plan_only:
        folder.mkdir(parents=True,exist_ok=True)
        upper.mkdir(parents=True,exist_ok=True)
    rowmax=[0.0]*n
    for k,(b,rows) in enumerate(zip(m["cones"],sparse)):
        for group in parts(b["order"],rows):
            tri=triangle(group)
            norm={i:0.0 for i in group}
            for i,j,pos in tri:
                for h,(a,v) in rows[pos]:
                    val=abs(math.ldexp(float(algebraic(a,v)),powers[h] if h>=0 else 0))
                    norm[i]=max(norm[i],val)
                    norm[j]=max(norm[j],val)
            exp={i:round(power(norm[i])/2) for i in group}
            for i,j,pos in tri:
                for h,(a,v) in rows[pos]:
                    if h>=0:
                        rowmax[h]=max(rowmax[h],abs(math.ldexp(float(algebraic(a,v)),exp[i]+exp[j])))
            plan.append(dict(block=k,group=group,row_exponents=[exp[i] for i in group]))
    powers=[power(v) for v in rowmax]
    if plan_only:
        dest=run/"cluster"
        dest.mkdir(exist_ok=True)
        (dest/"transform.json").write_text(json.dumps(dict(variable_exponents=powers,blocks=plan)))
        return
    seed_path=run/"input/mosek-start.json"
    seed=load(seed_path) if seed_path.is_file() else None
    if seed:
        given=seed["transform"]
        assert len(given["variable_exponents"])==n
        assert [(b["block"],b["group"]) for b in given["blocks"]]==[(b["block"],b["group"]) for b in plan]
        assert all(isinstance(e,int) and abs(e)<=40 for e in given["variable_exponents"])
        assert all(len(b["group"])==len(b["row_exponents"]) and all(isinstance(e,int) and abs(e)<=40
                   for e in b["row_exponents"]) for b in given["blocks"])
        # Powers of two are an invertible choice of coordinates. Use those of
        # the starting point even when libm rounds a half-integer differently.
        powers=given["variable_exponents"]
        plan=given["blocks"]
    def decimal(v):
        return format(v,'.345g') if v else '0'
    def commonfile(name,writer):
        path=folder/name
        writer(path)
        target=upper/name
        if not target.exists():
            os.link(path,target)
    for idx,b in enumerate(plan):
        group=b["group"]
        exps=dict(zip(group,b["row_exponents"]))
        rows=sparse[b["block"]]
        tri=triangle(group)
        def write_block(path):
            constants=[]
            for i,j,pos in tri:
                c=next((algebraic(a,v) for h,(a,v) in rows[pos] if h==-1),0)
                constants.append(decimal(g.mul_2exp(g.mpfr(c),exps[i]+exps[j])))
            with path.open("w") as out:
                out.write('{"bilinear_bases_even":[["1"]],"bilinear_bases_odd":[],"c":')
                json.dump(constants,out,separators=(",",":"))
                out.write(',"B":[')
                zeros='"0",'
                for q,(i,j,pos) in enumerate(tri):
                    if q:
                        out.write(',')
                    fragments=[]
                    start=0
                    for h,(a,v) in rows[pos]:
                        if h<0:
                            continue
                        assert h>=start
                        fragments.append(zeros*(h-start))
                        value=-g.mul_2exp(algebraic(a,v),powers[h]+exps[i]+exps[j])
                        fragments.append('"'+decimal(value)+'",')
                        start=h+1
                    fragments.append(zeros*(n-start))
                    out.write('['+''.join(fragments)[:-1]+']')
                out.write(']}')
        commonfile(f"block_data_{idx}.json",write_block)
        commonfile(f"block_info_{idx}.json",lambda p:p.write_text(json.dumps(dict(dim=len(group),num_points=1))))
    commonfile("control.json",lambda p:p.write_text(json.dumps(dict(num_blocks=len(plan),command="Exact ungauged BFSS radial equal-time SDP"))))
    obj={j:algebraic(a,v) for j,(a,v) in m["objective"]}
    for side,sign in [("lower",-1),("upper",1)]:
        data=dict(constant=decimal(sign*obj.get(-1,0)),
                  b=[decimal(g.mul_2exp(g.mpfr(sign*obj.get(i,0)),powers[i])) for i in range(n)])
        (run/side/"sdp/objectives.json").write_text(json.dumps(data,separators=(",",":")))
    (run/"transform.json").write_text(json.dumps(dict(variable_exponents=powers,blocks=plan)))
    if seed:
        from audit_radial import positive
        from flint import ctx
        ctx.prec=768
        assert seed["transform"]==dict(variable_exponents=powers,blocks=plan)
        for side,values in seed["sides"].items():
            dest=run/side/"start"
            dest.mkdir(exist_ok=True)
            def write_vector(name,values):
                (dest/name).write_text(str(len(values))+" 1\n"+"\n".join(map(str,values))+"\n")
            write_vector("y.txt",values["y"])
            z=[g.mul_2exp(g.mpfr(v),p) for v,p in zip(values["y"],powers)]
            shifts=[]
            for idx,b in enumerate(plan):
                group=b["group"];ex=dict(zip(group,b["row_exponents"]));tri=triangle(group);d=len(group)
                x=list(map(g.mpfr,values["x"][idx]))
                assert len(x)==len(tri)
                write_vector(f"x_{idx}.txt",values["x"][idx])
                X=[w if i==j else w/2 for (i,j,pos),w in zip(tri,x)]
                Y=[g.mul_2exp(sum((algebraic(a,v)*(z[h] if h>=0 else 1) for h,(a,v) in sparse[b["block"]][pos]),g.mpfr(0)),ex[i]+ex[j]) for i,j,pos in tri]
                for name,mat in (("X",X),("Y",Y)):
                    # Keep SDPB's separate interior-point matrices positive.
                    # These shifts apply only to the initial iterate.
                    floor=g.mpfr("0")
                    while not positive(mat,d,str(floor)):
                        floor=g.mpfr("1e-18") if not floor else floor*16
                    if floor:
                        for j in range(d):mat[j*(j+1)//2+j]+=floor
                    shifts.append(str(floor))
                    def elem(i,j):return decimal(mat[max(i,j)*(max(i,j)+1)//2+min(i,j)])
                    (dest/f"{name}_matrix_{2*idx}.txt").write_text(f"{d} {d}\n"+"".join(" ".join(elem(i,j) for j in range(d))+"\n" for i in range(d)))
            (dest/"start-check.json").write_text(json.dumps(dict(max_start_only_shift=str(max(map(g.mpfr,shifts))),matrices=len(shifts))))
    (run/"preparation-complete.json").write_text(json.dumps(dict(variables=n,cones=len(plan),
               source_pencils=len(m["cones"]),coefficient_digits=345,working_bits=1280)))


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve(),"--plan-only" in sys.argv[2:])
