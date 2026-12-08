"""Construct an explicit finite parent witness along the exact positive recession ray."""
import argparse
import json
from fractions import Fraction
from build_radial_sdp import read,readgz,savegz
from check_moment_witness import evaluate,interval,ldl
from close_exact_dynamics import dec
from fermionic_kinematics import HERE,Q2,ONE,ZERO
from flint import arb,ctx


def get_point(child,side,input_file,witness="diagnostic-mosek"):
    if input_file:
        return [Q2(*a) for a in readgz(input_file)["point"]]
    out=child/witness
    tr=read(out/"transform.json")
    words=(out/side/"out/y.txt").read_text().split()
    return [Q2(str(Fraction(a)*Fraction(2)**v)) for a,v in zip(words[2:],tr["variable_exponents"])]


def main(parent,side,input_file=None,witness="diagnostic-mosek",output_name=None):
    if parent.relative_to(HERE).parts[0].startswith("SDP-139-"):
        from finite_schur_lift import lift_to
        lift_to(parent,side,witness,output_name or ("lifted-"+side+".json.gz"))
        return
    child=parent/"dual-face"
    z=get_point(child,side,input_file,witness)
    m=read(parent/"reduced/manifest.json")
    child_meta=read(child/"reduced/manifest.json")
    source=readgz(child/"reduced/joint-map.json.gz")
    assert len(z)==child_meta["variables"]
    before=[ZERO]*m["variables"]
    for j,v in zip(source["retained_coordinates"],z):before[j]=v
    face=read(parent/"recession/faces.json")
    direction=[Q2(*v) for v in readgz(parent/"recession/witness.json.gz")["exact"]]
    def exponent(x):
        return int(x.numerator).bit_length()-int(x.denominator).bit_length()
    scale=max(max(exponent(v.a),exponent(v.b)) for v in z)
    ctx.prec=max(768,4*scale+512)
    power=0
    must_add=False
    for record,b in zip(face["cones"],m["cones"]):
        rows=list(map(dec,readgz(parent/"reduced"/b["file"])["rows"]))
        p=[evaluate(r,before) for r in rows]
        ray=[evaluate({j:v for j,v in r.items() if j>=0},direction) for r in rows]
        keep=record["keep"]
        K=list(map(dec,record["kernel"]))
        T=K+[{i:ONE} for i in keep]
        def quad(v,l,r):
            return sum((a*c*v[max(i,j)*(max(i,j)+1)//2+min(i,j)] for i,a in l.items() for j,c in r.items()),ZERO)
        A=[[interval(quad(p,v,w)) for w in T] for v in T]
        D=[[interval(quad(ray,v,w)) for w in T] for v in T]
        nk=len(K)
        assert all(D[i][j]==0 for i in range(nk) for j in range(len(T)))
        if not ldl([line[:nk] for line in A[:nk]],arb(0)):
            raise ArithmeticError("Child point lacks certified strict positivity: "+b["tag"])
        if not keep:continue
        while not ldl([[v+(arb(2)**power*t if must_add else 0) for v,t in zip(row,delta)]
                        for row,delta in zip(A,D)],arb(0)):
            power+=16
            must_add=True
            if power>max(4096,8*scale+3072):raise ArithmeticError("Finite lift could not be verified")
    tau=Q2(2**power) if must_add else ZERO
    point=[v+tau*d for v,d in zip(before,direction)]
    obj=evaluate(dec(m["objective"]),point)
    assert obj==evaluate(dec(child_meta["objective"]),z)
    target=parent/(output_name or ("lifted-"+side+".json.gz"))
    savegz(target,dict(point=[v.pair() for v in point],objective=obj.pair(),ray_multiplier=tau.pair(),
              all_parent_cones_positive=True,strict_original_coordinate_congruence_verified=True,arb_bits=ctx.prec))
    print("VERIFIED_PARENT_MOMENT",side,interval(obj).str(34),tau.pair(),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("model")
    p.add_argument("side",choices=["lower","upper"])
    p.add_argument("--input",type=__import__("pathlib").Path)
    p.add_argument("--witness",default="diagnostic-mosek")
    p.add_argument("--output-name")
    a=p.parse_args()
    main(HERE/a.model,a.side,a.input,a.witness,a.output_name)
