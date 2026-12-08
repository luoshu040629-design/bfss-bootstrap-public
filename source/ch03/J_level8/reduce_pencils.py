"""Prove every pencil common kernel and the joint variable kernel before SDPB."""
import argparse
import gzip
import hashlib
import json

from build_radial_sdp import kernel, read, readgz, savegz
from close_exact_dynamics import dec, enc, substitute
from eliminate_graded_kinematics import reduce_source, replay
from fermionic_kinematics import HERE, ONE, ZERO, plus


def main():
    p=argparse.ArgumentParser()
    p.add_argument("model")
    args=p.parse_args()
    base=HERE/args.model
    model=read(base/"model.json")
    output=base/"reduced"
    output.mkdir(exist_ok=True)
    audit=[]
    gradients=set()
    for i,entry in enumerate(model["source_blocks"]):
        source=readgz(base/entry["file"])
        packed=list(map(dec,source["rows"]))
        n=source["d"]
        mat=[[packed[max(r,c)*(max(r,c)+1)//2+min(r,c)] for c in range(n)] for r in range(n)]
        free,vec=kernel([mat])
        keep=[j for j in range(n) if j not in free]
        retained=[mat[r][c] for rr,r in enumerate(keep) for c in keep[:rr+1]]
        assert len(keep)+len(vec)==n
        # The pivot-free subspace is a direct complement of K. Verify each
        # removed row, including the affine constant, in original coordinates.
        for removed,v in zip(free,vec):
            assert v[removed]==ONE and not any(k in free and k!=removed for k in v)
            for row in mat:
                residual={}
                for j,w in v.items():
                    plus(residual,row[j],w)
                assert not residual
        filename=f"cone-{i:03}.json.gz"
        savegz(output/filename,dict(d=len(keep),rows=[enc(r) for r in retained]))
        for row in retained:
            clean=tuple(sorted((j,v) for j,v in row.items() if j!=-1))
            if clean:
                gradients.add(clean)
        audit.append(dict(input=entry["file"],file=filename,source_order=n,order=len(keep),keep=keep,
                          proven_common_kernel=[enc(v) for v in vec],tag=entry["tag"]))
        if (i+1)%25==0:
            print("PENCIL_AUDIT",i+1,len(model["source_blocks"]),flush=True)
    obj=dec(model["objective"])
    gradients=sorted(gradients,key=lambda r:(len(r),tuple(k for k,v in r)))
    # Put auxiliaries first so sparse unit rows eliminate them early.
    coords=sorted({j for row in gradients for j,v in row}|{j for j in obj if j!=-1},reverse=True)
    idx={j:i for i,j in enumerate(coords)}
    rows=[({idx[k]:v for k,v in row},ZERO) for row in gradients]
    print("JOINT_KERNEL_START",len(rows),len(coords),flush=True)
    mapping,report=reduce_source(rows,len(coords))
    replay(rows,mapping)
    joint_free=[j for j,row in enumerate(mapping) if row=={j:ONE}]
    subset=[j for j in range(len(coords)) if j not in joint_free]
    residual=substitute({idx[k]:v for k,v in obj.items() if k!=-1},mapping)
    if residual:
        raise ArithmeticError("Objective couples to a proven lineality direction: "+str(enc(residual)))
    retained=[coords[j] for j in subset]
    keys={j:i for i,j in enumerate(retained)}
    def final(row):
        return {keys[k] if k!=-1 else -1:v for k,v in row.items() if k==-1 or k in keys}
    for rec in audit:
        raw=readgz(output/rec["file"])
        savegz(output/rec["file"],dict(d=raw["d"],rows=[enc(final(dec(r))) for r in raw["rows"]]))
    joint=dict(coordinates=coords,free_columns=joint_free,retained_coordinates=retained,
               null_map=[enc(r) for r in mapping],rank=report["rank"],independent_prime=report["independent_prime"],
               all_homogeneous_coefficients_and_objective_replayed=True)
    savegz(output/"joint-map.json.gz",joint)
    manifest=dict(case=model["case"],sources=model["sources"],time=model["time"],
                  source_equations=model["exact_equality_rank"],q2_source=True,
                  unscaled_source_equalities=True,source_model_sha256=hashlib.sha256((base/"model.json").read_bytes()).hexdigest(),
                  original_pencils=len(audit),cones=audit,variables=len(retained),objective=enc(final(obj)),
                  equality_free=model["exact_equality_free"],joint_rank=report["rank"],
                  joint_kernel_count=len(joint_free)+model["exact_equality_free"]-len(coords),
                  common_kernel_count=sum(r["source_order"]-r["order"] for r in audit),
                  all_matrix_and_joint_kernels_proved_exactly=True)
    (output/"manifest.json").write_text(json.dumps(manifest,indent=2))
    print("PENCILS_REDUCED",{k:v for k,v in manifest.items() if k not in ("cones","case","objective")},flush=True)


if __name__=="__main__":
    main()
