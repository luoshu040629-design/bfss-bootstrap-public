"""Iterate exact zero-cost facial reduction; retain every exposing certificate."""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE=Path(__file__).resolve().parent

def run(script,base,log,required=True,args=()):
    marker=os.environ.get("BFSS_FACE_PROGRESS")
    if marker:
        path=Path(marker)
        name=base.relative_to(HERE)
        tmp=path.with_suffix(".tmp")
        tmp.write_text(json.dumps(dict(stage=script,layer=len(name.parts)-1,model=str(name))))
        tmp.replace(path)
    with (base/log).open("w") as f:
        p=subprocess.run([sys.executable,"-u",str(HERE/script),base.relative_to(HERE).as_posix(),*args],stdout=f,stderr=subprocess.STDOUT)
    if p.returncode and required:raise RuntimeError(str(base/log))
    return p.returncode==0

def main(base):
    original=base
    history=[]
    while True:
        reduced=base/"reduced/manifest.json"
        if not reduced.is_file():run("reduce_pencils.py",base,"reduce.log")
        m=json.loads(reduced.read_text())
        faces=base/"recession/faces.json"
        if not faces.is_file() and original.name == "outer" and original.parent.parent.name == "degree10-endpoint":
            reference = original.parent.parent/f"SDP-{m['sources']}-t1d32-endpoint"/"outer"/base.relative_to(original)
            if reference != base and (reference/"recession/witness-audit.json").exists():
                run("replay_recession.py",base,"verified-neighbor-replay.log",False,("--fit","--reference",str(reference)))
        if not faces.is_file():run("recession_faces.py",base,"recession.log")
        audit=base/"recession/witness-audit.json"
        f=json.loads(faces.read_text())
        neighbor_attempted=False
        while not audit.exists() and f["free"]!=0:
            neighbor=HERE/f"SDP-{m['sources']}-t1d32"/base.relative_to(original)
            if not os.environ.get("BFSS_DISABLE_NEIGHBOR_REPLAY") and not neighbor_attempted and neighbor!=base and (neighbor/"recession/witness-audit.json").is_file():
                neighbor_attempted=True
                if run("replay_recession.py",base,"neighbor-direction.log",False,("--fit",)):
                    f=json.loads(faces.read_text())
                    break
            if run("find_recession_witness.py",base,"direction.log",False):break
            if m["sources"]==139 and run("partial_recession.py",base,"partial-direction.log",False):
                f=json.loads(faces.read_text())
                break
            n=f["free"]
            run("refine_recession_forms.py",base,"exposers.log")
            f=json.loads(faces.read_text())
            if f["free"]>n:raise ArithmeticError("Homogeneous chart dimension increased")
            if n==f["free"]:
                if m["sources"]==139 and run("dominant_recession.py",base,"dominant-search.log",False):
                    for fn in ("faces.json","witness.json.gz","witness-audit.json"):
                        shutil.copy2(base/"dominant-proposal"/fn,base/"recession"/fn)
                    f=json.loads(faces.read_text())
                break
        rec=dict(model=base.relative_to(HERE).as_posix(),variables=m["variables"],cones=len(m["cones"]),
                 total_cone_orders=sum(b["order"] for b in m["cones"]),recession_chart_free=f["free"])
        if f["free"]==0:
            rec["no_zero_cost_recession_proved"]=True
        elif audit.exists():
            A=json.loads(audit.read_text())
            rec["exposed_directions"]=A["total_exposed_directions"]
            assert A["exact"] and rec["exposed_directions"]>0
        else:
            raise ArithmeticError("Strict homogeneous witness unresolved in "+str(base))
        history.append(rec)
        (original/"cascade.json").write_text(json.dumps(history,indent=2))
        print("EXACT_FACE",rec,flush=True)
        if f["free"]==0:break
        if not (base/"dual-face/model.json").is_file():run("project_dual_face.py",base,"projection.log")
        base=base/"dual-face"

if __name__=="__main__":
    main(HERE/sys.argv[1])
