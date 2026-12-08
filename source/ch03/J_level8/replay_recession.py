"""Verify a neighboring time point's exposing ray in the current source pencils."""
import json
import sys
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from build_radial_sdp import read,readgz,savegz
from check_moment_witness import evaluate,interval,ldl
from close_exact_dynamics import dec,enc,substitute
from eliminate_graded_kinematics import reduce_source
from fermionic_kinematics import HERE,ONE,Q2,ZERO,plus
from flint import arb,ctx


def fit_on_kernel(forms,blocks,old,n,chart):
    """Solve for a new ray on the proposed kernel in this time point's own matrices."""
    if chart is None:
        unique=dict.fromkeys(tuple(sorted(row.items())) for row,_ in forms)
        chart,_=reduce_source([(dict(row),ZERO) for row in unique],n)
    free=[i for i,row in enumerate(chart) if row=={i:ONE}]
    if not free:return None
    from find_recession_witness import propose_cluster,propose_mosek
    print("NEIGHBOR_KERNEL_FREE",len(free),flush=True)
    with TemporaryDirectory() as tmp:
        dest=Path(tmp)
        for idx,(packed,b) in enumerate(zip(blocks,old["cones"])):
            savegz(dest/f"direction-{idx:03}.json.gz",dict(d=len(b["keep"]),
                rows=[enc(substitute(row,chart)) for row in packed]))
        proposal=propose_mosek if sys.platform=="win32" else propose_cluster
        try:y=proposal(dest,old,free)
        except ArithmeticError:return None
    coords=[ZERO]*n
    for i,x in zip(free,y):coords[i]=Q2(str(Fraction(str(x))))
    return [evaluate(row,coords) for row in chart]


def try_neighbor(base,fit=False,output=None,reference=None):
    model=read(base/"reduced/manifest.json")
    root=base
    while root.name=="dual-face":root=root.parent
    neighbor=reference if reference is not None else HERE/f"SDP-{model['sources']}-t1d32"/base.relative_to(root)
    if base==neighbor or not (neighbor/"recession/witness-audit.json").is_file():
        return False
    old=read(neighbor/"recession/faces.json")
    src=readgz(neighbor/"recession/witness.json.gz")
    z=[Q2(*v) for v in src["exact"]]
    if len(z)!=model["variables"] or len(old["cones"])!=len(model["cones"]):
        return False
    forms=[(dec(model["objective"]),ZERO)]
    forms[0][0].pop(-1,None)
    blocks=[]
    for record,cone in zip(old["cones"],model["cones"]):
        if (record["tag"],record["order"])!=(cone["tag"],cone["order"]):return False
        n=cone["order"]
        K=[dec(v) for v in record["kernel"]]
        keep=record["keep"]
        omitted=[j for j in range(n) if j not in keep]
        if len(K)!=len(omitted):return False
        for j,v in zip(omitted,K):
            if v.get(j)!=ONE or any(k!=j and k in v for k in omitted):return False
        rows=[dec(r) for r in readgz(base/"reduced"/cone["file"])["rows"]]
        for r in rows:r.pop(-1,None)
        for u in K:
            for j in range(n):
                eq={}
                for i,a in u.items():plus(eq,rows[max(i,j)*(max(i,j)+1)//2+min(i,j)],a)
                if eq:forms.append((eq,ZERO))
        blocks.append([rows[i*(i+1)//2+j] for k,i in enumerate(keep) for j in keep[:k+1]])
    chart=None
    if any(evaluate(row,z) for row,_ in forms):
        unique=dict.fromkeys(tuple(sorted(row.items())) for row,_ in forms)
        chart,_=reduce_source([(dict(row),ZERO) for row in unique],len(z))
        z=[evaluate(v,z) for v in chart]
    def verified(point):
        if any(evaluate(row,point) for row,_ in forms):return False
        for block,record in zip(blocks,old["cones"]):
            vals=[interval(evaluate(row,point)) for row in block]
            n=len(record["keep"])
            matrix=[[vals[max(i,j)*(max(i,j)+1)//2+min(i,j)] for j in range(n)] for i in range(n)]
            if not ldl(matrix,arb(0)):return False
        return True
    with ctx.workprec(768):
        if not verified(z):
            if not fit:return False
            z=fit_on_kernel(forms,blocks,old,len(z),chart)
            if z is None or not verified(z):return False
    ranks=[len(b["keep"]) for b in old["cones"]]
    if not sum(ranks):return False
    dest=output if output is not None else base/"recession"
    dest.mkdir(exist_ok=True)
    savegz(dest/"witness.json.gz",dict(exact=[v.pair() for v in z],ranks=ranks))
    (dest/"faces.json").write_text(json.dumps(dict(cones=old["cones"],free=None,
        neighboring_proposal=neighbor.relative_to(HERE).as_posix(),verified_at_time=model["time"])))
    (dest/"witness-audit.json").write_text(json.dumps(dict(exact=True,source_pencils_verified=len(ranks),
        total_exposed_directions=sum(ranks),slope=0,reduced_objective_variables=len(z),
        all_source_kernel_relations_exact=True,strict_on_each_exposed_range_verified_Arb_bits=768)))
    print("VERIFIED_NEIGHBOR_RAY",model["time"],sum(ranks),flush=True)
    return True


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("model")
    p.add_argument("--fit",action="store_true")
    p.add_argument("--output",type=Path)
    p.add_argument("--reference",type=Path)
    args=p.parse_args()
    raise SystemExit(0 if try_neighbor(HERE/args.model,args.fit,args.output,args.reference) else 1)
