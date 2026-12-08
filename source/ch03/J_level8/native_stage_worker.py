"""Prepare exact faces, then automatically submit the audited SDPB stage."""
import json
import os
import sys
import time
from pathlib import Path
from cluster_runtime import RUN,child_run,save
from submit_native_solver import submit


def main():
    cfg=json.loads((RUN/'native-stage-config.json').read_text());root=RUN.parent;lane=Path(cfg['lane'])
    point=json.loads((lane/'lane-config.json').read_text())['points'][0];t=point['time']
    base=lane/'degree10-endpoint'/('SDP-139-t'+t.replace('/','d')+'-endpoint')/'outer'
    while True:
        memory=dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines());available=int(memory['MemAvailable'].split()[0])*1024
        if available>=96*2**30:break
        save('native-stage-status.json',dict(stage='waiting for 96 GiB host memory',time=t,available_bytes=available));time.sleep(15)
    save('native-stage-status.json',dict(stage='exact native-coordinate recession faces',time=t))
    child_run([sys.executable,'-u',str(root/'native-face-program/native_recession_faces.py'),str(base),'--output',str(base/'recession-native-proposal')],
              'native-faces.log',14000)
    rec=submit(root,lane,os.environ['SLURM_JOB_ID'])
    save('native-stage-status.json',dict(stage='exact face proof complete; SDPB stage submitted automatically',time=t,solver=rec))


if __name__=='__main__':main()
