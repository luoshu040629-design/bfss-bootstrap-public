"""Publish intervals only when both endpoint certificates pass the raw-coordinate check."""
import csv
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path
from prepare import folder, root, times, radius

def read(path):return json.loads(path.read_text(encoding="utf-8-sig"))

def accepted_level8():
    run=folder(8);accepted={}
    for path in run.glob("*-independent-wl-audit.json"):
        audit=read(path);key=audit["Key"];row=read(run/(key+"-result.json"))
        if audit["Passed"] and row["Passed"] and audit["CertificateSHA256"]==hashlib.sha256((run/(key+"-certificate.npz")).read_bytes()).hexdigest():
            accepted[row["Time"],row["Component"],row["Sign"]]=row["Bound"]
    gate=root/"cluster-audit-pilot-verification.json"
    metadata=root/"cluster-audit-driver.json"
    if not gate.exists() or not metadata.exists():return accepted
    pilot=read(gate);expected=read(metadata)
    if not pilot.get("Passed") or not pilot.get("PilotComparisonPassed"):return accepted
    if pilot.get("SourceManifestSHA256")!=expected["ManifestSHA256"] or pilot.get("AuditDriverSHA256")!=expected["DriverSHA256"]:return accepted
    for path in (run/"cluster-reviewed").glob("*.json"):
        audit=read(path)
        if not audit.get("Passed") or not audit.get("NativeCandidatePassedAfterCorrection"):continue
        if audit.get("SourceManifestSHA256")!=expected["ManifestSHA256"] or audit.get("AuditDriverSHA256")!=expected["DriverSHA256"]:continue
        if not audit.get("OriginalSymbolicModelUsed") or audit.get("ArithmeticPrecision",0)<50 or audit.get("PSDCount")!=189:continue
        limits={"OriginalEqualityResidual":1e-8,"OriginalTerminalEqualityResidual":1e-8,
                "OriginalStaticIdentityCoefficientResidual":1e-8,"MaximumPSDViolation":1e-7}
        values=[audit.get(name,float("inf")) for name in limits]
        if not all(isinstance(value,(int,float)) and math.isfinite(value) and 0<=value<=limit for value,limit in zip(values,limits.values())):continue
        if audit["MaximumPSDViolation"]>=1e-7:continue
        key=audit["Time"],audit["Component"],audit["Sign"]
        if key[0] not in times or key[1] not in ("real","imag") or key[2] not in (1,-1):continue
        value=audit["Bound"]
        if not math.isfinite(value):continue
        if key not in accepted or key[2]*(value-accepted[key])>0:accepted[key]=value
    return accepted

def collect():
    rows=[]; summary={}
    for level in (6,8):
        run=folder(level); accepted={}
        if level==6 and (run/"original-static-identity-audit.json").exists():
            native=read(run/"realtime-results.json");audit=read(run/"original-static-identity-audit.json")
            lookup={(r["Time"],r["Component"],r["Sign"]):r for r in native}
            for h in audit["Directions"]:
                k=h["Time"],h["Component"],h["Sign"];r=lookup[k]
                if r["Passed"] and h["Passed"]:accepted[k]=r["Bound"]
        if level==8:
            accepted=accepted_level8()
        summary[str(level)]={"accepted_directions":len(accepted),"planned":4*len(times)}
        for t in [0.]+sorted(times):
            for part in ["imag","real"]:
                if t==0:
                    lo=hi=float(radius) if part=="real" else 0.
                elif all((t,part,s) in accepted for s in [1,-1]):
                    lo,hi=[accepted[t,part,s] for s in [1,-1]]
                else:continue
                assert lo<=hi+1e-8
                rows.append([level,str(radius),2,t,part,lo,hi,"initial condition" if t==0 else "audited numerical interval"])
    out=root/"bounds.csv";temp=out.with_suffix(f".{os.getpid()}.tmp")
    with temp.open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f);w.writerow(["level","x2_exact","bernstein_degree","t","component","lower","upper","basis"]);w.writerows(rows)
    temp.replace(out)
    summary_tmp=root/f"summary.{os.getpid()}.tmp"
    summary_tmp.write_text(json.dumps(summary,indent=2));summary_tmp.replace(root/"summary.json")
    print(summary)
    return summary
if __name__=="__main__":
    if "--watch" not in sys.argv: collect()
    else:
        while True:
            s=collect()
            if all(v["accepted_directions"]==v["planned"] for v in s.values()):break
            time.sleep(45)
