"""Distributed source-superalgebra and complete irrep-frame reconstruction."""
import argparse
import datetime
from fractions import Fraction as Fr
import gzip
import hashlib
import json
import os
from pathlib import Path
import pickle
import resource
import socket
import time
import traceback

from . import basis as B
from . import pairing as Pa
from . import physical_model as M
from .sector_worker import atomic


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--root',required=True,type=Path)
    args=parser.parse_args();root=args.root.resolve();stage=root/'source-stage'
    manifest=json.loads((stage/'manifest.json').read_text())
    worker=os.environ['SLURM_JOB_ID']
    identity=dict(job=worker,pid=os.getpid(),host=socket.gethostname(),source_sha256=manifest['input_sha256'])
    status=stage/'workers'/(worker+'.json')
    def progress(**fields):
        atomic(status,dict(identity,time=datetime.datetime.now().isoformat(),
                    peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**fields))
    progress(phase='checking-physical-source')
    try:
        proof=M.verify(lambda **kw:progress(**kw))
        atomic(stage/'physical-probes'/(worker+'.json'),proof)
        special={name:M.parts(poly) for name,poly in [('H',M.build()['H']),('gauss',M.build()['gauss'][2]),
                 ('J',M.rotation_highest()),('Q',M.build()['Q'][15])]} 
        # Immutable job-specific copy retains actual exact Ward generators.
        with gzip.open(stage/'physical-probes'/(worker+'.pkl.gz'),'wb') as f:pickle.dump(special,f,protocol=4)
    except Exception:
        atomic(stage/'failures'/('source-'+worker+'.json'),dict(identity,error=traceback.format_exc()))
        raise
    for task in manifest['tasks']:
        key=task['id'];output=stage/'completed'/(key+'.json');failure=stage/'failures'/(key+'.json')
        if output.exists() or failure.exists():continue
        claim=stage/'claims'/(key+'.json')
        try:
            with claim.open('x') as f:json.dump(dict(identity,task=task),f)
        except FileExistsError:continue
        started=time.monotonic();progress(phase='running-'+task['kind'],task=task)
        try:
            if task['kind']=='superalgebra':
                result=M.verify_super_pair(task['alpha'],task['beta'])
                assert result['passed'],result
            elif task['kind']=='irrep-frame':
                candidates=[t for t in manifest['basis_tasks'] if t['weight']==task['weight']]
                candidates.sort(key=lambda t:(t['weight_space_dimension'],t['grade']))
                reference=next(t for t in candidates if (root/'sectors'/(t['id']+'.json.gz')).exists())
                with gzip.open(root/'sectors'/(reference['id']+'.json.gz'),'rt') as f:data=json.load(f)
                h={tuple(map(tuple,data['monomials'][int(j)])):(Fr(q[0]),Fr(q[1])) for j,q in data['vectors'][0].items()}
                progress(phase='building-full-lowering-frame',task=task,reference=reference['id'])
                irrep=Pa.Irrep(tuple(task['weight']),h)
                assert len(irrep.nodes)==B.dimension(tuple(task['weight']))
                assert all(D>0 for D,_ in irrep.comps)
                path=stage/'frames'/(key+'.pkl.gz');temporary=path.with_name(path.name+'.'+worker+'.tmp')
                raw=pickle.dumps(dict(irrep=irrep,reference=h,reference_sector=reference['id']),protocol=4)
                with gzip.open(temporary,'wb') as f:f.write(raw)
                temporary.replace(path)
                result=dict(weight=task['weight'],dimension=len(irrep.nodes),
                            lowering_frame_complete_by_Weyl_dimension=True,Fischer_norms_positive_exactly=True,
                            reference_sector=reference['id'],pickle_sha256=hashlib.sha256(raw).hexdigest())
            else:raise ValueError(task['kind'])
            atomic(output,dict(identity,task=task,seconds=time.monotonic()-started,result=result,
                         peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
            claim.unlink();progress(phase='task-verified',task=task)
        except Exception:
            atomic(failure,dict(identity,task=task,error=traceback.format_exc()))
            progress(phase='task-failed',task=task,error=traceback.format_exc()[-1200:])
    progress(phase='worker-finished')


if __name__=='__main__':main()
