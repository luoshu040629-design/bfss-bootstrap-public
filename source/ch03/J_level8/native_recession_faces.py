"""The same exact recession-face algorithm, before native chart expansion.

Source PSD entries stay sparse. Homogeneous source equations and the existing
lineality gauge are retained explicitly, and every resulting null map is lifted
back to the unchanged reduced model exactly. Output uses its existing indices.
"""
import argparse
import hashlib
import json
import multiprocessing
import os
import time
from pathlib import Path
from build_radial_sdp import read,readgz,savegz,combination
from close_exact_dynamics import dec,enc,substitute
from eliminate_graded_kinematics import reduce_source,replay
from fermionic_kinematics import Q2,ONE,ZERO,plus
from recession_faces import positive,positive_relation
from fast_kernel import kernel

_MATS=None
_CONES=None
_DEST=None
_INDEX=None
_SYSTEM=None


def entry(packed,i,j):return packed[max(i,j)*(max(i,j)+1)//2+min(i,j)]


def finish_cone(idx):
    b=_CONES[idx];d=b['order'];proof=_DEST/'cone-proofs'/('cone-%03d.json'%idx)
    direction=_DEST/('direction-%03d.json.gz'%idx)
    if proof.exists() and direction.exists():
        old=read(proof)
        if old['native_face_system_sha256']==_SYSTEM:return idx,old['cone']
    shape=[{_INDEX[j]:v for j,v in r.items()} for r in _MATS[idx]]
    mat=[[entry(shape,i,j) for j in range(d)] for i in range(d)]
    free,null=kernel([mat]);keep=[j for j in range(d) if j not in free]
    for v in null:
        for line in mat:
            residual={}
            for j,a in v.items():plus(residual,line[j],a)
            assert not residual
    rec=dict(source=idx,tag=b['tag'],order=d,keep=keep,kernel=[enc(v) for v in null])
    savegz(direction,dict(d=len(keep),rows=[enc(mat[i][j]) for a,i in enumerate(keep) for j in keep[:a+1]]))
    proof.write_text(json.dumps(dict(native_face_system_sha256=_SYSTEM,cone=rec),indent=2));return idx,rec


def main(base,destination=None):
    started=time.time();dest=destination or base/'recession';dest.mkdir(exist_ok=True)
    model=read(base/'model.json');meta=read(base/'reduced/manifest.json')
    assert model.get('native_sparse_coordinate_chart')
    eq=readgz(base/'equality-map.json.gz');oldchart=list(map(dec,eq['map']));n=len(oldchart)
    retained=readgz(base/'reduced/joint-map.json.gz')['retained_coordinates'];index={j:i for i,j in enumerate(retained)}
    params={j for r in oldchart for j in r if j!=-1};assert all(oldchart[j]=={j:ONE} for j in params)
    gauges=params-set(retained);base_rank=model['exact_equality_rank']+len(gauges)
    prefix=[(dec(r),ZERO) for r,c in eq['rows']]+[({j:ONE},ZERO) for j in sorted(gauges)]
    objective={j:v for j,v in dec(model['source_objective']).items() if j!=-1}
    rows=prefix+[(objective,ZERO)];prefix_length=len(prefix);history=[];positive_proofs=[]
    input_sha=hashlib.sha256((base/'model.json').read_bytes()+(base/'reduced/manifest.json').read_bytes()).hexdigest()
    checkpoint=dest/'native-progress.json.gz'
    if checkpoint.exists():
        cached=readgz(checkpoint);assert cached['input_sha256']==input_sha
        rows=[(dec(r),ZERO) for r in cached['native_rows']];history=cached['history'];positive_proofs=cached['positive_proofs']
        if cached.get('faces_complete') and (dest/'faces.json').exists():return
    raw=[]
    for b,c in zip(model['source_blocks'],meta['cones']):
        assert b['tag']==c['tag'] and c['source_order']==b['d']
        entries=[{j:v for j,v in dec(r).items() if j!=-1} for r in readgz(base/b['file'])['source']]
        keep=c['keep'];raw.append([entry(entries,i,j) for a,i in enumerate(keep) for j in keep[:a+1]])
    for step in range(len(history),meta['variables']):
        phase=time.time();chart,report=reduce_source(sorted(rows,key=lambda r:len(r[0])),n);replay(rows,chart)
        assert all(k in index for r in chart for k in r)
        for j,r in enumerate(oldchart):
            homogeneous={k:v for k,v in r.items() if k!=-1}
            parameter_null={k:chart[k] if k in index else {} for k in homogeneous}
            assert substitute(homogeneous,parameter_null)==chart[j],('native/reduced null lift',j)
        assert not substitute(objective,chart)
        print('NATIVE_RECESSION_LINEAR_MAP',step,report['rank']-base_rank,report['free'],time.time()-phase,flush=True)
        seen=set();mats=[]
        def add(source,shape):
            if not shape:return
            key=tuple(sorted(shape.items()))
            if key not in seen:seen.add(key);rows.append((source,ZERO))
        for native,b in zip(raw,meta['cones']):
            shape=[substitute(r,chart) for r in native];d=b['order'];diag=[entry(shape,i,i) for i in range(d)]
            for i,x in enumerate(diag):
                if not x:
                    for j in range(d):add(entry(native,i,j),entry(shape,i,j))
            for i,x in enumerate(diag):
                if not x:continue
                for j in range(i):
                    y=entry(shape,i,j)
                    if not y or not diag[j]:continue
                    probes=(next(iter(x)),next(iter(diag[j])),next(iter(y)))
                    for sign in (ONE,-ONE):
                        if any(x.get(k,ZERO)+diag[j].get(k,ZERO)+y.get(k,ZERO)*sign*2 for k in probes):continue
                        test=dict(x);plus(test,diag[j],ONE);plus(test,y,sign*2)
                        if not test:
                            for k in range(d):
                                add(combination((ONE,entry(native,i,k)),(sign,entry(native,j,k))),
                                    combination((ONE,entry(shape,i,k)),(sign,entry(shape,j,k))))
            mats.append(shape)
        if not seen:
            forms={};uses={};normal=[]
            for bi,(shape,b) in enumerate(zip(mats,meta['cones'])):
                for i in range(b['order']):
                    x=entry(shape,i,i)
                    if not x:continue
                    pivot=x[min(x)]
                    if not positive(pivot):pivot=-pivot
                    row={k:v/pivot for k,v in x.items()};key=tuple(sorted(row.items()))
                    if key not in forms:forms[key]=len(normal);normal.append(row)
                    uses.setdefault(forms[key],[]).append((bi,i,pivot))
            cert=positive_relation(normal)
            if cert:
                proof=[]
                for k,v in cert.items():
                    bi,i,pivot=uses[k][0];proof.append([bi,i,(v/pivot).pair()])
                    for bi,j,_ in uses[k]:
                        for h in range(meta['cones'][bi]['order']):add(entry(raw[bi],j,h),entry(mats[bi],j,h))
                positive_proofs.append(dict(step=step,weights=proof,earlier_equation_count=len(rows)-len(seen)-prefix_length))
                print('EXACT_POSITIVE_DIAGONAL_EXPOSURE',len(cert),len(seen),flush=True)
        record=dict(stage=step,rank=report['rank']-base_rank,free=report['free'],new_rows=len(seen))
        history.append(record);print('RECESSION_FACES',record,'seconds',time.time()-phase,flush=True)
        savegz(checkpoint,dict(input_sha256=input_sha,native_rows=[enc(r) for r,c in rows],history=history,positive_proofs=positive_proofs))
        if not seen:break
    reduced_chart=[{index[k]:v for k,v in chart[j].items()} for j in retained]
    lift=[{index[k]:v for k,v in r.items() if k in index} for r in oldchart]
    reduced_rows=[(substitute(r,lift),ZERO) for r,c in rows[prefix_length:]]
    assert all(r for r,c in reduced_rows)
    for r,c in reduced_rows:assert not substitute(r,reduced_chart)
    free=[j for j,r in enumerate(reduced_chart) if r=={j:ONE}]
    assert len(free)==report['free'] and not substitute({j:v for j,v in dec(meta['objective']).items() if j!=-1},reduced_chart)
    system=hashlib.sha256(json.dumps([enc(r) for r,c in rows],separators=(',',':')).encode()).hexdigest()
    global _MATS,_CONES,_DEST,_INDEX,_SYSTEM
    _MATS,_CONES,_DEST,_INDEX,_SYSTEM=mats,meta['cones'],dest,index,system
    (dest/'cone-proofs').mkdir(exist_ok=True);exposed=[None]*len(mats)
    with multiprocessing.get_context('fork').Pool(int(os.environ.get('BFSS_GEOMETRY_WORKERS','8'))) as pool:
        for count,(idx,rec) in enumerate(pool.imap_unordered(finish_cone,range(len(mats)),chunksize=1),1):
            exposed[idx]=rec
            if count%25==0:print('NATIVE_FACE_KERNELS',count,len(mats),flush=True)
    savegz(dest/'chart.json.gz',dict(chart=[enc(r) for r in reduced_chart],rows=[[enc(r),c.pair()] for r,c in reduced_rows],free=free))
    audit=dict(history=history,positive_diagonal_relation_proofs=positive_proofs,cones=exposed,
               original_variables=meta['variables'],free=report['free'],objective_slope_exactly_zero=True,
               homogeneous_rows_replayed=True,native_sparse_reduction=True,
               native_homogeneous_equalities_and_gauge_replayed_exactly=True,
               entire_native_to_existing_reduced_null_lift_replayed_exactly=True,
               unchanged_unscaled_source_model_sha256=input_sha,native_face_system_sha256=system,
               native_equation_rank=report['rank'],independent_prime=report['independent_prime'],seconds=time.time()-started)
    (dest/'faces.json').write_text(json.dumps(audit,indent=2))
    print('RECESSION_CHART',report['free'],sum(len(b['keep']) for b in exposed),sum(b['order'] for b in exposed),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('model');p.add_argument('--output',type=Path);a=p.parse_args()
    main(Path(a.model),a.output)
