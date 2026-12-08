"""Replay native common kernels behind every reused PSD congruence."""
import json
import sys
import time
from pathlib import Path
from close_exact_dynamics import dec,readgz,substitute
from compare_cubic_radius import node_tag
from fermionic_kinematics import ONE,Q2,plus,read


def verify(root,geometry):
    cfg=read(geometry/'geometry-config.json');source=Path(cfg['source_model'])
    full=geometry/'degree10-endpoint'/source.name
    marker=full/'native-congruence-equivalence-audit.json'
    if marker.exists():return True
    if not (full/'sparse-chart-audit.json').exists():return False
    model=read(full/'model.json');chart=list(map(dec,readgz(full/'equality-map.json.gz')['map']))
    maps=readgz(full/'outer/congruences.json.gz')
    base=root.parent/'BFSS-equal-time-energy-fixed-MC-K10-20261124/L8-kinetic'
    quadratic=read(base/'SDP-139-t1d32-endpoint/reduced/manifest.json')
    candidates={}
    for b in quadratic['cones']:
        group,_=node_tag(b['tag'])
        candidates.setdefault(group,[]).append(b)
    reports=[]
    for b in model['source_blocks']:
        V=list(map(dec,maps[b['tag']]))
        assert all(len(v)==1 and next(iter(v.values()))==ONE for v in V)
        keep=[next(iter(v)) for v in V];omitted=sorted(set(range(b['d']))-set(keep))
        group,_=node_tag(b['tag']);vecs=[]
        for r in omitted:
            found=None
            for prior in candidates[group]:
                for v in map(dec,prior['proven_common_kernel']):
                    if v.get(r)==ONE and set(v)-{r}<=set(keep):found=v;break
                if found is not None:break
            assert found is not None,(b['tag'],r,'no exact complement candidate')
            vecs.append(found)
        raw=list(map(dec,readgz(full/b['file'])['source']));n=b['d']
        for v in vecs:
            for i in range(n):
                r={}
                for j,a in v.items():plus(r,raw[max(i,j)*(max(i,j)+1)//2+min(i,j)],a)
                assert not substitute(r,chart),(b['tag'],i,'native common-kernel replay failed')
        assert len(keep)+len(vecs)==n
        reports.append(dict(tag=b['tag'],native_order=n,projected_order=len(keep),native_kernel_vectors_replayed=len(vecs)))
    result=dict(all_native_PSD_congruences_equivalent=True,
                all_removed_native_matrix_directions_are_exact_common_kernels=True,
                no_equality_scaling=True,native_PSD_blocks=len(reports),time=model['time'],blocks=reports,
                initial_state_feasibility_not_inferred_from_this_linear_audit=True)
    marker.write_text(json.dumps(result,indent=2));print('NATIVE_CONGRUENCES_PROVED',model['time'],len(reports),flush=True)
    return True


def main(root):
    deadline=time.time()+23*3600
    while time.time()<deadline:
        receipts=read(root/'submissions.json');done=0
        for r in receipts:
            geometry=Path(read(Path(r['Directory'])/'lane-config.json')['geometry_lane'])
            if verify(root,geometry):done+=1
        if done==len(receipts):return
        time.sleep(30)
    raise TimeoutError('Congruence proof watcher time budget exhausted; completed proofs preserved')


if __name__=='__main__':main(Path(sys.argv[1]))
