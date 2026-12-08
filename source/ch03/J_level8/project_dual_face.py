"""Compress dual PSD multipliers onto the proven kernel of a homogeneous witness."""
import argparse
import hashlib
import json
from build_radial_sdp import read,readgz,savegz
from close_exact_dynamics import dec,enc
from fermionic_kinematics import HERE,ONE,plus


def main(base):
    model=read(base/"model.json")
    src=base/"reduced"
    m=read(src/"manifest.json")
    face=read(base/"recession/faces.json")
    proof=read(base/"recession/witness-audit.json")
    witness=readgz(base/"recession/witness.json.gz")
    assert proof["exact"] and len(witness["ranks"])==len(m["cones"])
    dest=base/"dual-face"
    dest.mkdir(exist_ok=True)
    n=m["variables"]
    new=dict(case=model["case"],sources=m["sources"],time=m["time"],source_blocks=[],
        used_variables=n,exact_equality_rank=0,exact_equality_free=n,objective=m["objective"],
        source_objective=m["objective"],q2_source=True,
        dual_face_projected_exactly=True,source_model_sha256=hashlib.sha256((src/"manifest.json").read_bytes()).hexdigest())
    savegz(dest/"equality-map.json.gz",dict(used_ids=list(range(n)),map=[enc({j:ONE}) for j in range(n)],rows=[]))
    for k,(record,b,rank) in enumerate(zip(face["cones"],m["cones"],witness["ranks"])):
        assert rank==len(record["keep"]) and record["tag"]==b["tag"]
        basis=list(map(dec,record["kernel"]))
        if not basis:continue
        rows=list(map(dec,readgz(src/b["file"])["rows"]))
        packed=[]
        for i,vi in enumerate(basis):
            for vj in basis[:i+1]:
                row={}
                for j,a in vi.items():
                    for t,c in vj.items():
                        plus(row,rows[max(j,t)*(max(j,t)+1)//2+min(j,t)],a*c)
                packed.append(enc(row))
        filename=f"pencil-{len(new['source_blocks']):03}.json.gz"
        savegz(dest/filename,dict(d=len(basis),source=packed,rows=packed))
        new["source_blocks"].append(dict(tag=b["tag"],file=filename,d=len(basis),parent=k))
    (dest/"model.json").write_text(json.dumps(new,indent=2))
    print("PROJECTED_DUAL_FACE",len(new["source_blocks"]),sum(b["d"] for b in new["source_blocks"]),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("model")
    main(HERE/p.parse_args().model)
