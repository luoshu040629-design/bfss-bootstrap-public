"""Rebuild only time-dependent equations; immutable native PSD sources reused.

The equal-time, non-mixed builder has time only in weak equations and endpoint
reconstruction. Reconstruct those equations independently, replay the template
exactly, and recompute the unscaled affine elimination for the new horizon.
"""
import hashlib
import json
import sys
from fractions import Fraction
from math import comb
from pathlib import Path
from build_radial_sdp import combination,savegz
from close_exact_dynamics import dec,enc,readgz,substitute
from eliminate_graded_kinematics import reduce_source,replay
from energy_observables import energy_rows
from fermionic_kinematics import HERE,ONE,ZERO,Q2,plus,read
from retarget_observable import link


def timed_rows(time,closed,ref,model):
    T=Q2(time);h,l=closed['h'],closed['l'];degree=10;nodes=11
    dm=list(map(dec,readgz(HERE/'closed-dynamics/exact-descriptor-map.json.gz')))
    squeezed=list(map(dec,ref['squeezed']))
    xinit=[{j+nodes*l if j!=-1 else -1:v for j,v in row.items()} for row in squeezed[h:]]
    def path(row,i):return {j-h+i*l if j!=-1 else -1:v for j,v in row.items()}
    def moment(row,power):
        return combination(*[(Q2(str(Fraction(comb(i,power),nodes*comb(degree,power)))),path(row,i)) for i in range(power,nodes)])
    equations=[];ends=[]
    def equation(r):
        r=dict(r);c=r.pop(-1,ZERO)
        if r or c:equations.append((r,c))
    for j in range(h,h+l):
        if dm[j]=={j:ONE}:continue
        left={j:ONE};rhs={}
        for k,v in dm[j].items():
            if k==h+2*l:rhs[-1]=v
            elif k>=h+l:rhs[k-l]=v
            else:assert k>=h;left[k]=-v
        initial=combination(*[(v,xinit[k-h]) for k,v in left.items()])
        final=combination((ONE,initial),(T,moment(rhs,0)))
        for m in range(1,nodes):equation(combination((ONE,final),(-Q2(m),moment(left,m-1)),(-T,moment(rhs,m))))
        ends.append((j,left,final))
    assert len(ends)==model['closed_differential_rows']
    for _,left,final in ends:
        endpoint={j-h+nodes*l+h+l if j!=-1 else -1:v for j,v in left.items()}
        equation(combination((ONE,endpoint),(-ONE,final)))
    residual=dict(energy_rows(closed)['kinetic']);obj={-1:residual.pop(-1)} if -1 in residual else {}
    for j,left,final in ends:
        if j in residual:
            v=residual[j];plus(obj,final,v);plus(residual,left,-v)
    assert not residual
    return equations,obj


def main():
    cfg=read(HERE/'geometry-config.json');template=Path(cfg['template_model']);dest=Path(cfg['source_model'])
    if (dest/'retime-audit.json').exists():return
    dest.mkdir(exist_ok=True,parents=True);(dest/'outer').mkdir(exist_ok=True)
    model=read(template/'model.json');template_time=model['time'];eq=readgz(template/'equality-map.json.gz')
    assert model['sources']==139 and model['time_test_degree']==10 and model['endpoint_Gram_PSD'] and not model.get('mixed_form')
    closed=readgz(HERE/'closed-dynamics/source-and-closure.json.gz');ref=readgz(HERE/'thermal-boundary/maps.json.gz')
    index={j:i for i,j in enumerate(eq['used_ids'])}
    def pack(r):return {index[j] if j!=-1 else -1:v for j,v in r.items()}
    previous,obj=timed_rows(model['time'],closed,ref,model)
    packed=[[enc(pack(r)),c.pair()] for r,c in previous]
    assert packed==eq['rows'][:len(packed)]
    assert enc(pack(obj))==model['source_objective']
    new_rows,obj=timed_rows(cfg['time'],closed,ref,model)
    equations=[(pack(r),c) for r,c in new_rows]+[(dec(r),Q2(*c)) for r,c in eq['rows'][len(packed):]]
    mapping,report=reduce_source(equations,len(eq['used_ids']));replay(equations,mapping)
    n=len(mapping);chart=[{-1 if j==n else j:v for j,v in r.items()} for r in mapping]
    savegz(dest/'equality-map.json.gz',dict(used_ids=eq['used_ids'],map=[enc(r) for r in chart],rows=[[enc(r),c.pair()] for r,c in equations]))
    for b in model['source_blocks']:link(template/b['file'],dest/b['file'])
    model.update(time=cfg['time'],source_objective=enc(pack(obj)),objective=enc(substitute(pack(obj),chart)),
                 exact_equality_rank=report['rank'],exact_equality_free=report['free'],independent_prime_rank=report['independent_prime_rank'])
    (dest/'model.json').write_text(json.dumps(model,indent=2))
    outer=read(template/'outer/model.json');outer['time']=cfg['time']
    (dest/'outer/model.json').write_text(json.dumps(outer,indent=2))
    link(template/'outer/congruences.json.gz',dest/'outer/congruences.json.gz')
    audit=dict(template=str(template),time=cfg['time'],template_time=template_time,
               template_weak_and_endpoint_equations_and_objective_exactly_reconstructed=True,
               all_new_unscaled_equalities_replayed_exactly=True,time_dependent_equations=len(new_rows),
               immutable_native_PSD_files_reused=len(model['source_blocks']),
               source_builder_sha256=hashlib.sha256((HERE/'build_radial_sdp.py').read_bytes()).hexdigest())
    (dest/'retime-audit.json').write_text(json.dumps(audit,indent=2));print('RETIMED_NATIVE_SOURCE',json.dumps(audit),flush=True)


if __name__=='__main__':main()
