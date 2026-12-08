"""Continue exactly the same immutable J problem from the sparse face proof."""
import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path
from cluster_runtime import RUN,child_run,save


def link_tree(source,dest):
    dest.mkdir(exist_ok=True,parents=True)
    for p in source.iterdir():
        q=dest/p.name
        if p.is_dir():link_tree(p,q)
        elif not q.exists():os.link(p,q)


def immutable_problem_sha(full):
    model=json.loads((full/'model.json').read_text());h=hashlib.sha256()
    for p in [full/'model.json',full/'equality-map.json.gz',*[full/b['file'] for b in model['source_blocks']]]:
        h.update(hashlib.sha256(p.read_bytes()).digest())
    return h.hexdigest()


def main():
    config=json.loads((RUN/'native-cache-config.json').read_text());lane=Path(config['lane'])
    cfg=json.loads((lane/'lane-config.json').read_text());t=cfg['points'][0]['time']
    name='SDP-139-t'+t.replace('/','d')+'-endpoint';source=lane/'degree10-endpoint'/name
    if (source/'observable-result.json').exists():
        cached=json.loads((source/'observable-result.json').read_text())
        if cached.get('both_optimality_audits_passed') and cached.get('full_native_dual_audits_passed'):
            save('native-cache-status.json',dict(stage='complete; existing audited result reused',time=t,result=str(source/'observable-result.json')))
            return
    proposal=source/'outer/recession-native-proposal'
    assert (proposal/'faces.json').exists()
    full=lane/'native-exact-cache'/name;outer=full/'outer';outer.mkdir(exist_ok=True,parents=True)
    for src,dst in ((source,full),(source/'outer',outer)):
        for p in src.iterdir():
            if p.is_file() and not p.name.endswith('.log') and not (dst/p.name).exists():os.link(p,dst/p.name)
    assert immutable_problem_sha(source)==immutable_problem_sha(full)
    link_tree(source/'outer/reduced',outer/'reduced');link_tree(proposal,outer/'recession')
    save('native-cache-status.json',dict(stage='continuing exact facial reduction from sparse proof',time=t,
         immutable_native_problem_sha256=immutable_problem_sha(full)))
    os.environ['BFSS_FACE_PROGRESS']=str(RUN/'face-progress.json')
    os.environ['BFSS_DISABLE_NEIGHBOR_REPLAY']='1'
    reference=RUN.parent/'L8-flow-t1d32/native-exact-cache/SDP-139-t1d32-endpoint/outer'
    if t!='1/32' and (reference/'recession/witness-audit.json').exists():
        alias=lane/'SDP-139-t1d32'
        if alias.is_symlink() or not alias.exists():
            temp=alias.with_name(alias.name+'.native-reference.tmp')
            if temp.is_symlink():temp.unlink()
            temp.symlink_to(reference,target_is_directory=True);temp.replace(alias)
            os.environ['BFSS_EXACT_FACE_REFERENCE']=str(alias)
    child_run([sys.executable,'-u',str(lane/'complete_faces.py'),str(outer.relative_to(lane))],'remaining-faces.log',170000)
    cascade=json.loads((outer/'cascade.json').read_text());final=lane/cascade[-1]['model']
    solve=outer/'cluster-sdpb';solve.mkdir(exist_ok=True)
    if not (solve/'input').exists():(solve/'input').symlink_to(final,target_is_directory=True)
    for fn in ('cluster_runtime.py','drive_radial.py','prepare_radial.py','audit_radial.py','exact_qsqrt2.py'):shutil.copy2(lane/fn,solve/fn)
    (solve/'configuration.json').write_text(json.dumps(dict(sides=['lower','upper'],target='1e-22')))
    save('native-cache-status.json',dict(stage='SDPB lower and upper with native-source audits',time=t,solver_directory=str(solve)))
    child_run([sys.executable,'-u',str(solve/'drive_radial.py'),str(solve)],'SDPB.log',170000)
    result=json.loads((solve/'result.json').read_text());assert result['both_optimality_audits_passed'] and result['full_native_dual_audits_passed']
    definition=json.loads((full/'model.json').read_text())['definition']
    result.update(level=8,sources=139,observable='flow',time=t,horizon=t,definition=definition,degree=10,
         source_model=str(full),solver_directory=str(solve),canonical_source_model=str(source),
         immutable_native_problem_sha256=immutable_problem_sha(full),
         exact_same_native_problem_as_original=True,fixed_initial_fourfermion=cfg['fixed_initial_fourfermion'],
         strict_interval_certificate=False,full_native_primal_optimality_verified=False,
         bounds=json.loads((solve/'sample-results.json').read_text()))
    done=full/'observable-result.json';done.write_text(json.dumps(result,indent=2))
    canonical=source/'observable-result.json'
    if not canonical.exists():
        temp=canonical.with_suffix('.native-cache.tmp');temp.write_text(json.dumps(result,indent=2));temp.replace(canonical)
    save('native-cache-status.json',dict(stage='complete; both bounds passed audits',time=t,result=str(done)))


if __name__=='__main__':main()
