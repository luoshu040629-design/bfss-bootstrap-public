"""Restartable exact highest-weight queue, isolated from all earlier BFSS jobs."""
import argparse
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import resource
import socket
import sys
import time
import traceback

from . import basis as B


def atomic(path, document):
    temporary=path.with_name(path.name+'.%d.tmp'%os.getpid())
    temporary.write_text(json.dumps(document,indent=2))
    temporary.replace(path)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--worker',required=True)
    args=parser.parse_args()
    root=args.root.resolve()
    manifest=json.loads((root/'task-manifest.json').read_text())
    identity=dict(worker=args.worker,host=socket.gethostname(),pid=os.getpid(),job=os.getenv('SLURM_JOB_ID'),
                  input_sha256=manifest['input_sha256'])
    status=root/'workers'/('%s.json'%args.worker)
    for folder in ('claims','sectors','workers','failures'):
        (root/folder).mkdir(exist_ok=True)

    def progress(**fields):
        atomic(status,dict(identity,time=datetime.datetime.now().isoformat(),
                           peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**fields))

    for task in manifest['tasks']:
        key=task['id']
        output=root/'sectors'/(key+'.json.gz')
        failure=root/'failures'/(key+'.json')
        if output.exists() or failure.exists():
            continue
        claim=root/'claims'/(key+'.json')
        try:
            with claim.open('x') as f:
                json.dump(dict(identity,task=task,time=datetime.datetime.now().isoformat()),f)
        except FileExistsError:
            continue
        started=time.monotonic()
        try:
            def report(**fields):
                progress(task=task,seconds=time.monotonic()-started,**fields)
            result=B.highest_weight_sector(task['grade'],task['weight'],task['multiplicity'],report)
            assert result['raising_matrix_columns']==task['weight_space_dimension']
            assert result['dimension']==task['irrep_dimension']
            result.update(identity,task_id=key,seconds=time.monotonic()-started)
            raw=json.dumps(result,separators=(',',':')).encode()
            temporary=output.with_name(output.name+'.%d.tmp'%os.getpid())
            with gzip.open(temporary,'wb') as f:f.write(raw)
            temporary.replace(output)
            atomic(output.with_suffix('.sha256.json'),dict(SHA256=hashlib.sha256(raw).hexdigest(),
                   input_sha256=manifest['input_sha256'],task_id=key,rows=len(result['vectors']),
                   original_raising_replay_exact=True,independence_exact=True,seconds=result['seconds']))
            report(phase='sector-verified')
        except Exception:
            atomic(failure,dict(identity,task=task,time=datetime.datetime.now().isoformat(),error=traceback.format_exc()))
            progress(task=task,phase='sector-failed',error=traceback.format_exc()[-1000:])
        finally:
            # Only our successful claim is removed. Failed sectors retain their claim and full error.
            if output.exists():claim.unlink()
    progress(phase='worker-finished')


if __name__=='__main__':main()
