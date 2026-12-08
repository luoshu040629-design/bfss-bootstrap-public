"""Store the validated time SDP once in CSR form for batch workers."""
from pathlib import Path
import gc
import json
import numpy as np
from scipy import sparse

def affine(d):
    p=np.asarray(d["positions"],dtype=int).reshape(-1,2)-1
    return sparse.csr_matrix((d["values"],(p[:,0],p[:,1])),shape=d["shape"]),np.asarray(d["constant"])
def add(result,key,m):
    m=m.tocsr();m.sort_indices()
    result[key+"_v"]=m.data;result[key+"_i"]=m.indices
    result[key+"_p"]=m.indptr;result[key+"_s"]=m.shape
def unpack(z,key):
    return sparse.csr_matrix((z[key+"_v"],z[key+"_i"],z[key+"_p"]),shape=tuple(z[key+"_s"]))
def save_models(folder):
    ref=None
    for part in ["imag","real"]:
        for sign in [1,-1]:
            model=json.loads((folder/f"numeric-L8-{part}-sign{sign}.json").read_text())
            eq={}
            for k in ["eqbase","eqsign","eqtime"]:
                A,c=affine(model[k]);eq[k]=(A,c)
            if ref is None:
                ref=eq;data=dict(n=model["n"],ell=model["ell"],x2=model["x2"])
                dims=[];mats=[[],[]];cons=[[],[]]
                for block in model["blocks"]:
                    dims.append(block["dimension"])
                    for j,k in enumerate(["base","inverse"]):
                        A,c=affine(block[k]);mats[j].append(A);cons[j].append(c)
                for j,k in enumerate(["base","inverse"]):
                    add(data,k,sparse.vstack(mats[j]));data[k+"_c"]=np.concatenate(cons[j])
                data["dims"]=dims
                for k,(A,c) in eq.items():add(data,k,A);data[k+"_c"]=c
                np.savez_compressed(folder/"compact-model.npz",**data)
            delta={}
            for k,(A,c) in eq.items():
                add(delta,k,A-ref[k][0]);delta[k+"_c"]=c-ref[k][1]
            np.savez_compressed(folder/f"compact-{part}-{sign}.npz",**delta)
            del model;gc.collect()
def load_model(folder,part,sign,t):
    with np.load(folder/"compact-model.npz",allow_pickle=False) as z,np.load(folder/f"compact-{part}-{sign}.npz",allow_pickle=False) as h:
        eq=[(unpack(z,k)+unpack(h,k),z[k+"_c"]+h[k+"_c"]) for k in ["eqbase","eqsign","eqtime"]]
        A=eq[0][0]+eq[1][0]+t*eq[2][0];c=eq[0][1]+eq[1][1]+t*eq[2][1]
        B=unpack(z,"base")+unpack(z,"inverse")/t;b=z["base_c"]+z["inverse_c"]/t
        blocks=[];p=0
        for dim in z["dims"]:
            d=int(dim);q=p+d*(d+1)//2;blocks.append((d,B[p:q],b[p:q]));p=q
        return int(z["n"]),int(z["ell"])-1,A,c,blocks
if __name__=="__main__":
    save_models(Path(__file__).resolve().parent/"L8")
