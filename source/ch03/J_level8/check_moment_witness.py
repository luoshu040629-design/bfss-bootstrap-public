"""Turn a printed moment vector into an exact feasible point of the relaxation."""
import argparse
import hashlib
import json
from fractions import Fraction
from functools import lru_cache
from close_exact_dynamics import dec,enc,readgz,substitute
from fermionic_kinematics import HERE,Q2,ZERO,ONE,read
from flint import arb,ctx


def rational(v):
    return Q2(str(Fraction(v)))


def interval(v):
    return arb(v.a)+arb(2).sqrt()*arb(v.b)


def ldl(matrix,margin):
    n=len(matrix)
    lower=[[] for _ in range(n)]
    diag=[]
    for i in range(n):
        for j in range(i):
            v=matrix[i][j]-sum((a*b*t for a,b,t in zip(lower[i],lower[j],diag)),arb(0))
            lower[i].append(v/diag[j])
        pivot=matrix[i][i]-margin-sum((v*v*t for v,t in zip(lower[i],diag)),arb(0))
        if not pivot>0:return False
        diag.append(pivot)
    return True


def evaluate(row,z):
    return sum((v*(z[j] if j>=0 else ONE) for j,v in row.items()),ZERO)


def main(base,witness,side):
    m=read(base/"reduced/manifest.json")
    tr=read(witness/"transform.json")
    src=witness/side/"out/y.txt"
    words=src.read_text().split()
    assert int(words[0])==m["variables"] and words[1]=="1"
    z=[rational(v)*Q2(str(Fraction(2)**e)) for v,e in zip(words[2:],tr["variable_exponents"])]
    assert len(z)==m["variables"]
    vals={j:v for j,v in zip(readgz(base/"reduced/joint-map.json.gz")["retained_coordinates"],z)}
    eq=readgz(base/"equality-map.json.gz")
    raw=[vals.get(i,ZERO) for i in range(len(eq["map"]))]
    x=[evaluate(dec(row),raw) for row in eq["map"]]
    for row,c in eq["rows"]:
        assert evaluate(dec(row),x)+Q2(*c)==ZERO
    obj=evaluate(dec(m["objective"]),z)
    assert obj==evaluate(dec(read(base/"model.json")["source_objective"]),x)
    ctx.prec=512
    blocks=[]
    for k,b in enumerate(m["cones"]):
        rows=readgz(base/"reduced"/b["file"])["rows"]
        native=readgz(base/b["input"])
        packed=[evaluate(dec(row),z) for row in rows]
        entries=[evaluate(dec(row),x) for row in native["source"]]
        keep=b["keep"]
        assert packed==[entries[r*(r+1)//2+s] for i,r in enumerate(keep) for s in keep[:i+1]]
        for v in b["proven_common_kernel"]:
            vec=dec(v)
            assert all(sum((a*entries[max(i,j)*(max(i,j)+1)//2+min(i,j)] for j,a in vec.items()),ZERO)==ZERO for i in range(b["source_order"]))
        d=len(keep)
        for bits in (ctx.prec,1024,2048,4096):
            if bits<ctx.prec:
                continue
            ctx.prec=bits
            mat=[[interval(packed[max(i,j)*(max(i,j)+1)//2+min(i,j)]) for j in range(d)] for i in range(d)]
            if ldl(mat,arb(0)):
                break
        else:
            raise ArithmeticError("Printed point does not verify PSD on "+b["tag"])
        blocks.append(b["tag"])
    report=dict(side=side,sources=m["sources"],time=m["time"],relaxation_objective=obj.pair(),
                objective_display=interval(obj).str(32),cone_pencils_verified=len(blocks),
                exact_unscaled_eq_rows=len(eq["rows"]),all_native_kernels_replayed=True,
                exact_algebraic_point=True,strictly_feasible_on_reduced_matrices=True,
                arb_bits=ctx.prec,positive_shift_imposed=False,
                y_sha256=hashlib.sha256(src.read_bytes()).hexdigest())
    (witness/side/"verified-moment.json").write_text(json.dumps(report,indent=2))
    print(report["side"],report["objective_display"],len(blocks))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("model")
    p.add_argument("witness")
    p.add_argument("side",choices=("lower","upper"))
    a=p.parse_args()
    main(HERE/a.model,HERE/a.model/a.witness,a.side)
