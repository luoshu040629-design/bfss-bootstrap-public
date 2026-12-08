"""Audited four-point pilot; reuse shared native matrices and preserve all outputs."""
import json
import os
import shutil
import sys
import time
import traceback
from fractions import Fraction
from pathlib import Path
from cluster_runtime import RUN,save,child_run
from fourpoint_observables import DEFINITIONS


def progress(stage,**kw):
    save('pipeline-status.json',dict(stage=stage,updated=time.time(),job_id=os.environ.get('SLURM_JOB_ID'),
                                   node=os.environ.get('SLURM_NODELIST'),**kw))


def execute(script,args,log):
    child_run([sys.executable,'-u',str(RUN/script),*map(str,args)],log,170000)


def main():
    config=json.loads((RUN/'lane-config.json').read_text())
    level,name=config['level'],config['observable']; channels=config['sources']
    execute('fourpoint_observables.py',[],'observable-audit.log')
    completed=[]
    for point in config['points']:
        t=point['time']; horizon=point['horizon']; initial=t=='0'
        tag='initial' if initial else 't'+t.replace('/','d')
        full=RUN/'degree10-endpoint'/f'SDP-{channels}-{tag}-endpoint'
        outer=full/'outer'; solve=outer/'cluster-sdpb'; done=full/'observable-result.json'
        context=dict(level=level,observable=name,time=t,horizon=horizon,completed=completed)
        if done.exists() and json.loads(done.read_text()).get('both_optimality_audits_passed'):
            completed.append(t);continue
        if name=='flow' and initial:
            full.mkdir(parents=True,exist_ok=True)
            done.write_text(json.dumps(dict(context,lower='0',upper='0',analytical=True,
                proof='exact squeezed boundary map gives J(0)=0',both_optimality_audits_passed=True),indent=2))
            completed.append(t);continue
        h=Fraction(horizon)
        source=Path(config['geometry_lane'])/'degree10-endpoint'/f'SDP-{channels}-t{h.numerator}d{h.denominator}-endpoint'
        while not (source/'outer/reduced/manifest.json').exists():
            progress('waiting for shared exact geometry; no duplicate matrix generation',geometry=str(source),**context)
            time.sleep(30)
        if not (full/'retarget-audit.json').exists():
            progress('replaying new objective on immutable shared geometry',**context)
            execute('retarget_observable.py',[source,full,name]+(['initial'] if initial else []),tag+'-retarget.log')
        progress('objective-specific exact facial reduction',**context)
        os.environ['BFSS_FACE_PROGRESS']=str(RUN/'face-progress.json')
        os.environ['BFSS_DISABLE_NEIGHBOR_REPLAY']='1'
        execute('complete_faces.py',[outer.relative_to(RUN)],tag+'-faces.log')
        cascade=json.loads((outer/'cascade.json').read_text()); final=RUN/cascade[-1]['model']
        solve.mkdir(parents=True,exist_ok=True)
        if not (solve/'input').exists():(solve/'input').symlink_to(final,target_is_directory=True)
        for fn in ('cluster_runtime.py','drive_radial.py','prepare_radial.py','audit_radial.py','exact_qsqrt2.py'):
            shutil.copy2(RUN/fn,solve/fn)
        (solve/'configuration.json').write_text(json.dumps(dict(sides=['lower','upper'],target='1e-22')))
        progress('SDPB lower and upper, followed by original-source numerical audits',**context)
        execute('drive_radial.py',[solve],tag+'-SDPB.log')
        result=json.loads((solve/'result.json').read_text()); assert result['both_optimality_audits_passed']
        result.update(context,definition=DEFINITIONS[name],degree=10,source_model=str(full),
                      solver_directory=str(solve),strict_interval_certificate=False,
                      full_native_primal_optimality_verified=False,
                      bounds=json.loads((solve/'sample-results.json').read_text()))
        done.write_text(json.dumps(result,indent=2)); completed.append(t)
        progress('sample passed reduced optimality and full-native dual audits',**dict(context,completed=completed))
    progress('all pilot samples complete',**dict(config,completed=completed))


if __name__=='__main__':
    try:main()
    except Exception:
        save('pipeline-failure.json',dict(time=time.time(),traceback=traceback.format_exc()))
        progress('failed; all partial files and iteration outputs preserved')
        raise
