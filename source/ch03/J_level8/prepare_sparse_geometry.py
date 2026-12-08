"""Use the audited native affine chart, avoiding the dense projected chart.

No equality is scaled and no PSD constraint is removed. Congruences are only
the existing, exactly proved common-kernel complements of the quadratic model.
"""
import hashlib
import json
import os
import multiprocessing
from pathlib import Path
from build_radial_sdp import savegz
from close_exact_dynamics import dec, enc, readgz, substitute
from compare_cubic_radius import project
from eliminate_graded_kinematics import reduce_source, replay
from fermionic_kinematics import HERE, ONE, ZERO, Q2, plus, read
from fourpoint_observables import rows
from retarget_observable import link


_CHART=None
_SOURCE=None
_OUTER=None


def build_block(job):
    i,b,V=job
    raw=readgz(_SOURCE/b['file'])
    src=project(list(map(dec,raw['source'])),V)
    quotient=[substitute(r,_CHART) for r in src]
    count=sum(map(len,quotient));filename='pencil-%03d.json.gz'%i
    savegz(_OUTER/filename,dict(d=len(V),source=[enc(r) for r in src],rows=[enc(r) for r in quotient]))
    return i,count


def main():
    cfg=read(HERE/'geometry-config.json'); source=Path(cfg['source_model'])
    dst=HERE/'degree10-endpoint'/source.name
    if (dst/'sparse-chart-audit.json').exists():
        print('REUSED_PREPARED_GEOMETRY',str(dst),flush=True); return
    dst.mkdir(parents=True,exist_ok=True); outer=dst/'outer';outer.mkdir(exist_ok=True)
    pair=read(HERE.parent/'fixed-initial-pair.json')
    closed=readgz(HERE/'closed-dynamics/source-and-closure.json.gz')
    ref=readgz(HERE/'thermal-boundary/maps.json.gz')
    native=read(source/'model.json'); old=readgz(source/'equality-map.json.gz')
    chart=list(map(dec,old['map'])); n=len(chart)
    index={j:i for i,j in enumerate(old['used_ids'])}
    boundary=list(map(dec,ref['squeezed'])); added=[]
    for name in ('fermion9','fermion36'):
        r=substitute(rows(closed)[name],boundary)
        r={index[j+11*closed['l']] if j!=-1 else -1:v for j,v in r.items()}
        plus(r,{-1:ONE},-Q2(*pair['initial_pair_Qsqrt2'][name]))
        c=r.pop(-1,ZERO); added.append((r,c))
    binding_rows=[]
    for r,c in added:
        z=substitute(r,chart);plus(z,{-1:ONE},c);binding_rows.append(z)
    coords=sorted({j for r in binding_rows for j in r if j!=-1});ix={j:i for i,j in enumerate(coords)}
    eqs=[({ix[j]:v for j,v in r.items() if j!=-1},r.get(-1,ZERO)) for r in binding_rows]
    binding,rep=reduce_source(eqs,len(coords));replay(eqs,binding);assert rep['rank']==2
    transform={j:{j:ONE} for j in range(n)}
    for j,r in zip(coords,binding):transform[j]={coords[k] if k<len(coords) else -1:v for k,v in r.items()}
    chart=[substitute(r,transform) for r in chart]
    allrows=old['rows']+[[enc(r),c.pair()] for r,c in added]
    for r,c in allrows:
        z=substitute(dec(r),chart);plus(z,{-1:ONE},Q2(*c));assert not z
    eq=dict(old,map=[enc(r) for r in chart],rows=allrows)
    savegz(dst/'equality-map.json.gz',eq);link(dst/'equality-map.json.gz',outer/'equality-map.json.gz')
    native['case']=dict(native['case'],fixed_initial_fourfermion=pair['initial_pair_Qsqrt2'],
                       fixed_initial_fourfermion_source='same exact pair as the level7 J grid',
                       fixed_initial_fourfermion_MC_measurement=False)
    native['exact_equality_rank']+=2;native['exact_equality_free']-=2
    native['independent_prime_rank']+=2;native['exposed_source_rows']+=2
    native['fixed_initial_fourfermion_equations']=2
    native['source_geometry']=str(source)
    native['objective']=enc(substitute(dec(native['source_objective']),chart))
    (dst/'model.json').write_text(json.dumps(native,indent=2))
    old_outer=read(source/'outer/model.json')
    maps=readgz(source/'outer/congruences.json.gz')
    old_index={b['tag']:b for b in old_outer['source_blocks']}
    projected=dict(native);projected.pop('quotient_pencils_deferred',None)
    projected['source_blocks']=[]
    projected['native_sparse_coordinate_chart']=True
    total_entries=0;max_entries=0;jobs=[]
    for i,b in enumerate(native['source_blocks']):
        link(source/b['file'],dst/b['file'])
        if b['tag'] not in maps:raise ArithmeticError('Missing PSD family '+b['tag'])
        V=list(map(dec,maps[b['tag']]))
        assert len(V)==old_index[b['tag']]['d']
        filename='pencil-%03d.json.gz'%i
        projected['source_blocks'].append(dict(tag=b['tag'],d=len(V),file=filename))
        jobs.append((i,b,V))
    global _CHART,_SOURCE,_OUTER
    _CHART,_SOURCE,_OUTER=chart,source,outer
    workers=int(os.environ.get('BFSS_GEOMETRY_WORKERS','8'))
    with multiprocessing.get_context('fork').Pool(workers) as pool:
        for finished,(i,count) in enumerate(pool.imap_unordered(build_block,jobs,chunksize=1),1):
            total_entries+=count;max_entries=max(max_entries,count)
            if finished%5==0:print('SPARSE_NATIVE_CHART',finished,len(jobs),total_entries,max_entries,'last',i,flush=True)
    assert len(projected['source_blocks'])==len(old_outer['source_blocks'])==len(native['source_blocks'])
    savegz(outer/'congruences.json.gz',maps)
    (outer/'model.json').write_text(json.dumps(projected,indent=2))
    report=dict(source=str(source),source_manifest_sha256=hashlib.sha256((source/'model.json').read_bytes()).hexdigest(),
                all_unscaled_equalities_replayed_exactly=True,all_native_PSD_blocks_retained=True,
                native_PSD_blocks=len(native['source_blocks']),added_exact_initial_equalities=2,
                initial_pair_compatibility_at_level8='to be checked by the SDP; only level7 certified so far',
                chart='native equality map followed by two exact initial bindings',
                projected_coefficient_count=total_entries,max_block_coefficient_count=max_entries,
                common_kernel_congruences_source=str(source/'outer/congruences.json.gz'))
    (dst/'sparse-chart-audit.json').write_text(json.dumps(report,indent=2))
    print('PREPARED_SPARSE_GEOMETRY',json.dumps(report),flush=True)


if __name__=='__main__': main()
