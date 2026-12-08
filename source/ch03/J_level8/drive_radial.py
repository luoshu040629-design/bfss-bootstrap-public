"""Guard resource use and solve both signs on exactly the same cone input."""
import json
import gzip
import os
import sys
import time
import traceback
import shutil
import tempfile
from pathlib import Path

from cluster_runtime import RUN,START,save,status,mpi as base_mpi,child_run,read_vector


def mpi(*args):
    command=base_mpi(*args)
    if NODE_SCRATCH:
        pos=command.index("--bind")+1
        command[pos]+=","+NODE_SCRATCH+":/dev/shm"
    return command


def check_packing():
    import gmpy2 as g
    g.get_context().precision=256
    folder=RUN/"analytic/sdp"
    folder.mkdir(parents=True,exist_ok=True)
    files={"control.json":dict(num_blocks=1,command="Degree-zero sign and packing check"),
           "objectives.json":dict(constant="0",b=["1"]),
           "block_info_0.json":dict(dim=2,num_points=1),
           "block_data_0.json":dict(bilinear_bases_even=[["1"]],bilinear_bases_odd=[],
                                     c=["1","0","1"],B=[["0"],["-1"],["0"]])}
    for name,value in files.items():(folder/name).write_text(json.dumps(value))
    child_run(mpi(folder,RUN/"analytic/out",RUN/"analytic/ck",256,100,"1e-30"),"analytic/solver.log",600)
    a,b,c=read_vector(RUN/"analytic/out/x_0.txt")
    z,=read_vector(RUN/"analytic/out/y.txt")
    assert max(abs(a+c-1),abs(b+1),abs(z-1),abs(a+b*z+c))<g.mpfr("1e-20")
    save("analytic-packing-check.json",dict(passed=True,moment=str(z),bound=str(a+c)))


def main():
    import flint,gmpy2
    meta=json.loads((RUN/"input/model.json").read_text())
    save("environment.json",dict(flint=flint.__version__,gmpy2=gmpy2.version(),job=os.environ.get("SLURM_JOB_ID")))
    status("analytic-packing")
    check_packing()
    status("packing-exact-algebraic-matrices")
    child_run([sys.executable,str(RUN/"prepare_radial.py"),str(RUN)],"prepare.log",3600)
    results={}
    settings=json.loads((RUN/"configuration.json").read_text())
    order=settings.get("sides") or (("upper","lower") if (RUN/"upper/start").exists() else ("lower","upper"))
    for side in order:
        status("SDPB-"+side)
        command=mpi(RUN/side/"sdp",RUN/side/"out",RUN/side/"ck",1024,700,settings.get("target","1e-22"))
        if settings.get("resume_ck"):
            ck=Path(settings["resume_ck"])
            assert (ck/"checkpoint.json").is_file() and (ck/"block_timings").is_file()
            shutil.copyfile(ck/"block_timings",RUN/side/"sdp/block_timings")
            command+=["--initialCheckpointDir",str(ck),"--stepLengthReduction","0.6"]
        elif (RUN/side/"start/start-check.json").is_file():
            command+=["--initialCheckpointDir",str(RUN/side/"start"),"--stepLengthReduction","0.6"]
        child_run(command,side+"/solver.log",80000)
        status("original-source-audit-"+side)
        child_run([sys.executable,str(RUN/"audit_radial.py"),str(RUN),side],side+"/audit.log",7200)
        witness=json.loads((RUN/side/"native-audit.json").read_text())
        data={p.name:p.read_text() for p in (RUN/side/"out").glob("x_*.txt")}
        data["y.txt"]=(RUN/side/"out/y.txt").read_text()
        data["out.txt"]=(RUN/side/"out/out.txt").read_text()
        with gzip.open(RUN/side/"native-certificate.json.gz","wt",compresslevel=5) as stream:
            json.dump(dict(solver_vectors=data),stream,separators=(",",":"))
        results[side]={k:v for k,v in witness.items() if k!="blocks"}
        save("sample-results.json",results)
    status("pulling dual certificates back to the complete native K10 model")
    full = RUN.parent.parent
    auditor = RUN.parents[3]/"audit_energy_source.py"
    assert auditor.exists() and (full/"model.json").exists()
    child_run([sys.executable,str(auditor),str(full),str(RUN)],"full-source-audit.log",14400)
    passed=all(w["numerical_optimality_audit_passed"] for w in results.values())
    save("result.json",dict(sources=meta["sources"],time=meta["time"],requested_sides=list(order),
         requested_optimality_audits_passed=passed,both_optimality_audits_passed=len(results)==2 and passed,full_native_dual_audits_passed=True,seconds=time.time()-START))
    status("finished-both-audits",passed=passed)
    if not passed: raise ArithmeticError("Native optimality audit failed; retain outputs for refinement")


if __name__=="__main__":
    try:
        # MPI windows and vader both need space inside /dev/shm on this node.
        available=shutil.disk_usage("/dev/shm").free
        if available < 4*2**30:
            candidates=[Path("/tmp"),RUN]
            tmp=next(p for p in candidates if shutil.disk_usage(str(p)).free>=4*2**30)
            with tempfile.TemporaryDirectory(prefix="bfss-mpi-",dir=str(tmp)) as NODE_SCRATCH:
                save("mpi-storage.json",dict(shared_memory_free=available,backing_directory=NODE_SCRATCH))
                main()
        else:
            NODE_SCRATCH=None
            main()
    except Exception as exc:
        save("failure.json",dict(error=repr(exc),traceback=traceback.format_exc()))
        status("failed",error=repr(exc))
        raise
