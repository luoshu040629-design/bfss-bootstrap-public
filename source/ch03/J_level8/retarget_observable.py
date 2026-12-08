"""Reuse immutable native geometry, changing only an exactly replayed objective."""
import hashlib
import json
import os
import shutil
import sys
from fractions import Fraction
from pathlib import Path
from close_exact_dynamics import dec, enc, readgz, substitute
from fermionic_kinematics import HERE, ONE, Q2, plus, read
from fourpoint_observables import rows, derivative, DEFINITIONS


def link(source, dest):
    dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():
        assert source.stat().st_size==dest.stat().st_size
        assert hashlib.sha256(source.read_bytes()).digest()==hashlib.sha256(dest.read_bytes()).digest()
        return
    try:os.link(source,dest)
    except OSError:shutil.copy2(source,dest)


def source_objective(closed, ref, model, row, initial):
    h,l=closed['h'],closed['l']; degree=model['time_test_degree']; nodes=degree+1
    dm=list(map(dec,readgz(HERE/'closed-dynamics/exact-descriptor-map.json.gz')))
    init=substitute(row,list(map(dec,ref['squeezed'])))
    obj={j+nodes*l if j!=-1 else -1:v for j,v in init.items()}
    if not initial:
        rate=derivative(row,closed,dm)
        for i in range(nodes):
            plus(obj,{j-h+i*l if j!=-1 else -1:v for j,v in rate.items()},Q2(model['time'])/Q2(nodes))
    return obj


def retarget(source, dest, name, initial=False):
    closed=readgz(HERE/'closed-dynamics/source-and-closure.json.gz')
    ref=readgz(HERE/'thermal-boundary/maps.json.gz')
    row=rows(closed)[name]
    native=read(source/'model.json')
    assert native['time_test_degree']==10 and native['endpoint_Gram_PSD']
    assert native['case']['initial_E_and_F2_used_as_constraints']
    assert native['case']['reference_radius']=='3707/9000' and native['case']['dilation']=='21/20'
    assert native['equality_scaling'] is False
    eq=readgz(source/'equality-map.json.gz')
    used={j:i for i,j in enumerate(eq['used_ids'])}
    obj=source_objective(closed,ref,native,row,initial)
    packed={used[j] if j!=-1 else -1:v for j,v in obj.items()}
    # Independently replay the endpoint Gram representation in the full chart.
    chart=list(map(dec,eq['map']))
    if not initial:
        offset=11*closed['l']+closed['h']+closed['l']
        endpoint={used[j-closed['h']+offset] if j!=-1 else -1:v for j,v in row.items()}
        assert substitute(endpoint,chart)==substitute(packed,chart)
    copied=[]
    for src,dst in ((source,dest),(source/'outer',dest/'outer')):
        old=read(src/'model.json'); m=dict(old)
        emap=readgz(src/'equality-map.json.gz')
        assert emap['used_ids']==eq['used_ids'] and emap['rows']==eq['rows']
        m.update(observable=name,definition=DEFINITIONS[name],state_objective=enc(row),
                 observable_time='0' if initial else native['time'],objective_at_initial_state=initial,
                 source_objective=enc(packed),objective=enc(substitute(packed,list(map(dec,emap['map'])))),
                 geometry_reused_from=str(src),geometry_manifest_sha256=hashlib.sha256((src/'model.json').read_bytes()).hexdigest())
        for b in m['source_blocks']:link(src/b['file'],dst/b['file'])
        link(src/'equality-map.json.gz',dst/'equality-map.json.gz')
        if (src/'congruences.json.gz').exists():link(src/'congruences.json.gz',dst/'congruences.json.gz')
        dst.mkdir(parents=True,exist_ok=True)
        (dst/'model.json').write_text(json.dumps(m,indent=2))
        copied.append({'source':str(src),'pencils':len(m['source_blocks'])})
    # Common matrix kernels and joint null space are objective independent.
    # Reuse them only after the new objective annihilates every removed direction.
    cached=source/'outer/reduced'; target=dest/'outer/reduced'
    reused=False
    if (cached/'manifest.json').exists():
        joint=readgz(cached/'joint-map.json.gz')
        coords=joint['coordinates']; retained=joint['retained_coordinates']
        null={k:{coords[j]:v for j,v in dec(r).items()} for k,r in zip(coords,joint['null_map'])}
        newobj=dec(read(dest/'outer/model.json')['objective']); residual={}
        for j,v in newobj.items():
            if j!=-1:plus(residual,null.get(j,{j:ONE}),v)
        if not residual:
            red=read(cached/'manifest.json'); idx={j:i for i,j in enumerate(retained)}
            red['objective']=enc({idx[j] if j!=-1 else -1:v for j,v in newobj.items() if j==-1 or j in idx})
            red['source_model_sha256']=hashlib.sha256((dest/'outer/model.json').read_bytes()).hexdigest()
            red['common_kernels_reused_with_exact_new_objective_replay']=True
            for cone in red['cones']:link(cached/cone['file'],target/cone['file'])
            link(cached/'joint-map.json.gz',target/'joint-map.json.gz')
            (target/'manifest.json').write_text(json.dumps(red,indent=2)); reused=True
    report=dict(geometry=copied,observable=name,observable_time='0' if initial else native['time'],
                objective_replayed_against_endpoint_Gram=not initial,
                original_equations_and_PSD_pencils_unchanged=True,initial_conditions_unchanged=True,
                common_kernels_reused=reused,objective_specific_faces_not_reused=True)
    (dest/'retarget-audit.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    retarget(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],len(sys.argv)>4 and sys.argv[4]=='initial')
