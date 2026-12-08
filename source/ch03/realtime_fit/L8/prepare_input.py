import fcntl
import hashlib
import json
import subprocess
import sys
from seed_codec import unpack
def prepare(r):
    with (r/"prepare.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (r/"prepared.json").exists():return
        tables=unpack((r/"source-tables.xz").read_bytes())
        expected=json.loads((r/"source-tables.json").read_text())
        if set(tables)!=set(expected):raise ValueError("Missing source tables")
        for n,v in tables.items():
            p=r/n;p.parent.mkdir(exist_ok=True,parents=True)
            b=json.dumps(v,separators=(",",":"),allow_nan=False).encode()
            if hashlib.sha256(b).hexdigest()!=expected[n]:raise ValueError(n)
            p.write_bytes(b)
        del tables
        for n in ["reduce_orthonormal.py","assemble_native.py","prepare_terminal_lift.py"]:
            with (r/(n+".log")).open("w") as log:subprocess.run([sys.executable,str(r/n)],stdout=log,stderr=subprocess.STDOUT,cwd=r,check=True)
        red=json.loads((r/"orthonormal-reduction-L8.json").read_text())
        if red["free_count"]!=927 or max(max(row["MaximumRawMapResidual"],row["MaximumOriginResidual"]) for row in red["checks"])>1e-8:raise ValueError("Static affine map")
        from compact import save_models
        save_models(r)
        data=json.loads((r/"numeric-L8-real-sign1.json").read_text())
        if len(data["blocks"])!=189 or data["n"]!=23321 or data["x2"]!=3705721611463/9000000000000:raise ValueError("Incorrect target model")
        (r/"static-size.json").write_text(json.dumps({"free":red["free_count"]}))
        tmp=r/"prepared.tmp";tmp.write_text(json.dumps({"free":927,"variables":data["n"],"cones":189,"x2":data["x2"]}));tmp.replace(r/"prepared.json")
