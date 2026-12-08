"""Compute assigned directions from one read-only numerical model on a Slurm node."""
import concurrent.futures
import fcntl
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

r=Path(__file__).resolve().parent
def load(name):return json.loads((r/name).read_text())
def solve(entry):
    t,part,sign=entry
    key=f"{part}-sign{sign}-t{t}"
    with (r/(key+".lock")).open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        done=r/(key+"-remote.json")
        if done.exists():return
        tries=[]
        for script in ["solve_realtime_full.py","solve_realtime_manual_dual.py"]:
            with (r/(key+"-"+script+".log")).open("w") as log:
                ret=subprocess.run([sys.executable,str(r/script),"--time",str(t),"--part",part,"--sign",str(sign),"--seconds","600"],cwd=r,stdout=log,stderr=subprocess.STDOUT).returncode
            result=r/(key+"-result.json")
            row=json.loads(result.read_text()) if result.exists() else {}
            tries.append([script,ret,row.get("MaximumPSDViolation")])
            if "Bound" in row and row.get("OriginalEqualityResidual",1)<1e-4 and row.get("MaximumPSDViolation",1)<1e-5:break
        cert=r/(key+"-certificate.npz")
        report={"Key":key,"JobID":os.getenv("SLURM_ARRAY_JOB_ID"),"ArrayIndex":os.getenv("SLURM_ARRAY_TASK_ID"),"Attempts":tries,
                "CertificateSHA256":hashlib.sha256(cert.read_bytes()).hexdigest() if cert.exists() else None}
        tmp=done.with_suffix(".tmp");tmp.write_text(json.dumps(report));tmp.replace(done)
if __name__=="__main__":
    for n,d in load("input-manifest.json").items():
        if hashlib.sha256((r/n).read_bytes()).hexdigest()!=d:raise ValueError(n)
    from prepare_input import prepare
    prepare(r)
    tasks=load("assigned.json")[int(os.environ["SLURM_ARRAY_TASK_ID"])]
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(4,len(tasks))) as pool:list(pool.map(solve,tasks))
