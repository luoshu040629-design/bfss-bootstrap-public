"""Wall-clock RSS/CPU telemetry independent of slow symbolic phases."""
import argparse
import datetime
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from .sector_worker import atomic


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--root',required=True,type=Path)
    args=parser.parse_args();stage=args.root/'source-stage';job=os.environ['SLURM_JOB_ID']
    child=subprocess.Popen([sys.executable,'-m','su3_full_20261121.source_worker','--root',str(args.root)])
    peak=0;started=time.monotonic()
    while True:
        values={}
        try:
            for line in Path('/proc/%d/status'%child.pid).read_text().splitlines():
                if line.startswith(('VmRSS:','VmHWM:','Threads:')):
                    key,value=line.split(':',1);values[key]=int(value.strip().split()[0])
            peak=max(peak,values.get('VmHWM',0),values.get('VmRSS',0))
            stat=Path('/proc/%d/stat'%child.pid).read_text().split()
            values['CpuSeconds']=(int(stat[13])+int(stat[14]))/float(os.sysconf('SC_CLK_TCK'))
        except (FileNotFoundError,ProcessLookupError):pass
        code=child.poll()
        atomic(stage/'heartbeats'/(job+'.json'),dict(JobID=job,PID=child.pid,Time=datetime.datetime.now().isoformat(),
                       ElapsedSeconds=time.monotonic()-started,PeakRSSKiB=peak,ReturnCode=code,**values))
        if code is not None:break
        time.sleep(15)
    raise SystemExit(child.returncode)


if __name__=='__main__':main()
