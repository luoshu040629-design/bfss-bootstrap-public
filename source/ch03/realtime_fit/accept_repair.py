"""Use the original all-coordinate identity and Wolfram PSD replay before publication."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess
import sys
from prepare import folder,invoke
from collect import collect
out=folder(8)
def accept(t,part,sign):
    key=f'{part}-sign{sign}-t{t}';stage=out/'cone-repair'/key
    r=json.loads((stage/(key+'-result.json')).read_text())
    if not r['Passed']:return False
    before=out/'attempts'/key/('before-cone-repair-'+hashlib.sha256((out/(key+'-certificate.npz')).read_bytes()).hexdigest()[:12])
    before.mkdir(parents=True,exist_ok=True)
    suffixes=['-certificate.npz','-result.json','-original-identity.npz','-independent-wl-audit.json']
    if (out/(key+'-independent-wl-audit.json')).exists():
        old=json.loads((out/(key+'-independent-wl-audit.json')).read_text())
        if old.get('Passed') and sign*old['Bound']>=sign*r['Bound']:return True
    for suffix in suffixes:
        p=out/(key+suffix)
        if p.exists() and not (before/p.name).exists():shutil.copyfile(p,before/p.name)
    for suffix in suffixes[:2]:shutil.copyfile(stage/(key+suffix),out/(key+suffix))
    try:
        invoke(out,key+'-polished-identity',[sys.executable,str(out/'audit_raw_identity.py'),'--key',key])
        invoke(out,key+'-polished-replay',['wolframscript','-file',str(out/'replay_realtime.wls')],{'BFSS_AUDIT_KEY':key})
    except subprocess.CalledProcessError:
        for suffix in suffixes:
            p=before/(key+suffix)
            if p.exists():shutil.copyfile(p,out/p.name)
        return False
    collect();return True
if __name__=='__main__':raise SystemExit(0 if accept(float(sys.argv[1]),sys.argv[2],int(sys.argv[3])) else 2)
