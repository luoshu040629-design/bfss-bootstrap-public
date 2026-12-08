"""High-precision affine elimination using retained rows and pivot order.

All source coefficients and PSD entries are reused. No tensor contractions,
rank guessing, or coefficient cutoffs. Nonselected equalities remain in the
original-source verification; their affine defects are measured separately.
This is a numerical parameterization, not an exact proof for decimal data.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
from pathlib import Path
import argparse,json,time,gzip,heapq,hashlib
import numpy as np
import gmpy2 as g

ROOT=Path(__file__).parent
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def write(p,v):Path(p).write_text(json.dumps(v,indent=2),encoding='utf-8')

def run(out,bits=384,data=None,prior=None,face=None,split=None,temperature='1/2',radius_value='3707/9000',center_from=None,sparse_only=False,supplied_affine=None):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    data=Path(data) if data else ROOT/'data';meta=read(data/'manifest.json')
    prior=Path(prior) if prior else ROOT/'finiteN-method-20261019/rank-complete'
    face=Path(face) if face else ROOT/'finiteN-method-20261019/identity-face'
    g.get_context().precision=bits
    n=meta['Variables'];z0=g.mpfr(0);beta=1/g.mpfr(g.mpq(temperature));radius=g.mpfr(g.mpq(radius_value))
    configuration=dict(temperature=temperature,radius=radius_value,bits=bits,data=str(data.resolve()),prior=str(prior.resolve()),sparse_only=sparse_only)
    if (out/'configuration.json').exists() and read(out/'configuration.json')!=configuration:
        raise ValueError('Refusing to reuse elimination records for a different workpoint')
    write(out/'configuration.json',configuration)
    started=time.time()
    def status(stage,**kw):
        v=dict(stage=stage,updated=time.strftime('%Y-%m-%d %H:%M:%S'),seconds=time.time()-started,**kw)
        write(out/'preparation-status.json',v);print(json.dumps(v),flush=True)
    def fmt(v):return format(v,'.105g')
    def chunk(name):
        raw=read(data/name);rows=[{} for _ in range(raw['rows'])];h=[z0]*len(rows)
        for kind in ('matrix','constant'):
            for term in raw[kind]:
                fac=radius**term['radius_power']*beta**term['beta_power']
                for pos,s in zip(term['positions'],term['values']):
                    i=pos[0]-1;v=g.mpfr(str(s).replace('D','e').replace('d','e'))*fac
                    if kind=='constant':h[i]+=v
                    else:
                        j=pos[1]-1;t=rows[i].get(j,z0)+v
                        if t:rows[i][j]=t
                        else:rows[i].pop(j,None)
        return rows,h
    coordinate_file=prior/'coordinate-map.json'
    coords=read(coordinate_file) if coordinate_file.exists() else np.load(prior/'affine-coordinates.npz')
    pr=list(map(int,coords['pivot_rows']));pc=list(map(int,coords['pivot_columns']));free=list(map(int,coords['free_columns']))
    rank=len(pr);pindex={j:k for k,j in enumerate(pc)};findex={j:k for k,j in enumerate(free)}
    status('load-retained-equality-source',pivots=rank,free=len(free),precision_bits=bits)
    eq=[];rhs=[]
    for name in meta['EqualityFiles']:
        rows,h=chunk(name);eq.extend(rows);rhs.extend(h)
    original_rows=len(eq)
    for row in read(face/'implied-source-rows.json'):
        eq.append({int(j):g.mpfr(v) for j,v in row.items() if int(j)>=0 and g.mpfr(v)})
        rhs.append(g.mpfr(row.get('-1','0')))
    if split is None:split=len(np.load(ROOT/'finiteN-method-20261019/identity-complete/affine-coordinates.npz')['pivot_rows'])
    if supplied_affine:
        P=[];d=[];map_nnz=0;last=time.time()
        with gzip.open(supplied_affine,'rt',encoding='utf-8') as stream:
            for line in stream:
                c,terms=json.loads(line);row={int(j):g.mpfr(v) for j,v in terms}
                P.append(row);d.append(g.mpfr(c));map_nnz+=len(row)
        if len(P)!=n:raise ValueError('Supplied affine map has wrong dimension')
        status('reusing-parameter-map-with-required-all-row-replay',map_nnz=map_nnz)
    else:
        record_path=out/'elimination-records.jsonl.gz';records=[];record_nnz=0;last=time.time()
        def substitute_previous(row,h,k):
            row=row.copy()
            heap=[pindex[q] for q in row if q in pindex and pindex[q]<k];heapq.heapify(heap)
            while heap:
                t=heapq.heappop(heap);q=pc[t];v=row.pop(q,z0)
                if not v:continue
                _,c,rest=records[t];h+=v*c
                for a,b in rest.items():
                    old=row.get(a,z0);new=old+v*b
                    if new:
                        row[a]=new
                        if not old and a in pindex and pindex[a]<k:heapq.heappush(heap,pindex[a])
                    else:row.pop(a,None)
            return row,h
        if record_path.exists() and (out/'elimination-completed.json').exists():
            with gzip.open(record_path,'rt',encoding='utf-8') as stream:
                for line in stream:
                    j,c,terms=json.loads(line);records.append((j,g.mpfr(c),{int(q):g.mpfr(v) for q,v in terms}))
            if len(records)!=rank:raise ValueError('incomplete elimination records')
            pr=read(out/'elimination-completed.json')['pivot_rows']
            status('reuse-high-precision-elimination',pivots=rank)
        else:
            with gzip.open(record_path,'wt',encoding='utf-8',compresslevel=3) as stream:
                for k in range(rank):
                    j=pc[k]
                    if k==split:
                        status('prepare-coupled-rank-stage',rows=rank-split)
                        pending={i:substitute_previous(eq[i],rhs[i],k) for i in pr[k:]}
                        incidence={q:set() for q in pc[k:]}
                        row_scale={i:max(map(abs,row.values()),default=g.mpfr(1)) for i,(row,h) in pending.items()}
                        for i,(row,h) in pending.items():
                            for q in row:
                                if q in incidence:incidence[q].add(i)
                    if k<split:
                        i=pr[k];row,h=substitute_previous(eq[i],rhs[i],k)
                    else:
                        candidates=incidence[j]
                        if not candidates:raise ArithmeticError('No row for selected column '+str(j))
                        i=max(candidates,key=lambda r:abs(pending[r][0][j])/row_scale[r])
                        pr[k]=i;row,h=pending.pop(i)
                        for q in row:
                            if q in incidence:incidence[q].discard(i)
                    divisor=row.pop(j,z0)
                    if not divisor:raise ArithmeticError('Retained pivot is zero at index '+str(k))
                    c=-h/divisor;rest={q:-v/divisor for q,v in row.items() if v}
                    if any(q in pindex and pindex[q]<k for q in rest):raise ArithmeticError('Backward dependency')
                    records.append((j,c,rest));record_nnz+=len(rest)
                    if k>=split:
                        for other in list(incidence[j]):
                            rr,hh=pending[other];v=rr.pop(j);hh+=v*c
                            for q,b in rest.items():
                                old=rr.get(q,z0);new=old+v*b
                                if new:
                                    rr[q]=new
                                    if not old and q in incidence:incidence[q].add(other)
                                else:
                                    rr.pop(q,None)
                                    if q in incidence:incidence[q].discard(other)
                            pending[other]=(rr,hh)
                        incidence[j].clear()
                    stream.write(json.dumps([j,fmt(c),[[q,fmt(v)] for q,v in rest.items()]],separators=(',',':'))+'\n')
                    if record_nnz>9000000:raise MemoryError('Elimination fill budget exceeded; no coefficients discarded')
                    if time.time()-last>8:
                        status('high-precision-elimination',completed=k+1,total=rank,record_nnz=record_nnz);last=time.time()
            write(out/'elimination-completed.json',dict(pivots=rank,pivot_rows=pr,record_nnz=record_nnz,precision_bits=bits))
        P=[None]*n;d=[z0]*n
        for j in free:P[j]={findex[j]:g.mpfr(1)}
        map_nnz=len(free)
        for k in range(rank-1,-1,-1):
            j,c,rest=records[k];row={};h=c
            for q,v in rest.items():
                h+=v*d[q]
                for a,b in P[q].items():
                    new=row.get(a,z0)+v*b
                    if new:row[a]=new
                    else:row.pop(a,None)
            P[j]=row;d[j]=h;map_nnz+=len(row)
            records[k]=None
            if map_nnz>9000000:raise MemoryError('Affine map fill budget exceeded; no coefficients discarded')
            if time.time()-last>8:
                status('back-substitution',completed=rank-k,total=rank,map_nnz=map_nnz);last=time.time()
        del records
    if center_from:
        old=[]
        with gzip.open(Path(center_from)/'centered-affine-map.jsonl.gz','rt',encoding='utf-8') as stream:
            for line in stream:old.append(g.mpfr(json.loads(line)[0]))
        center=[old[j] for j in free]
        d=[v+sum((a*center[j] for j,a in row.items()),z0) for v,row in zip(d,P)]
    map_name='centered-affine-map.jsonl.gz' if sparse_only else 'affine-map.jsonl.gz'
    map_target=out/map_name
    if supplied_affine and sparse_only and not center_from:
        if map_target.exists() and not os.path.samefile(map_target,supplied_affine):map_target.unlink()
        if not map_target.exists():os.link(supplied_affine,map_target)
    else:
        if map_target.exists() and map_target.stat().st_nlink>1:map_target.unlink()
        with gzip.open(map_target,'wt',encoding='utf-8',compresslevel=3) as stream:
            for j in range(n):stream.write(json.dumps([fmt(d[j]),[[q,fmt(v)] for q,v in P[j].items()]],separators=(',',':'))+'\n')
    write(out/'coordinate-map.json',dict(original_variables=n,reduced_variables=len(free),free_columns=free,
        pivot_rows=pr,pivot_columns=pc,precision_bits=bits,no_coefficient_cutoff=True))
    def transform(row,h):
        result={}
        for j,v in row.items():
            h+=v*d[j]
            for q,a in P[j].items():
                w=result.get(q,z0)+v*a
                if w:result[q]=w
                else:result.pop(q,None)
        return result,h
    defects=[];maxcoef=z0;maxconst=z0;maxsum=z0;peakrow=-1
    for i,(row,h) in enumerate(zip(eq,rhs)):
        residual,c=transform(row,h);a=max(map(abs,residual.values()),default=z0);s=sum(map(abs,residual.values()),z0)
        maxcoef=max(maxcoef,a);maxconst=max(maxconst,abs(c))
        if s>maxsum:maxsum=s;peakrow=i
        defects.append([fmt(c),fmt(s)])
        if time.time()-last>8:
            status('replay-all-equality-maps',completed=i+1,total=len(eq),max_coefficient=fmt(maxcoef),max_constant=fmt(maxconst));last=time.time()
    report=dict(passed_numerical_redundancy=max(maxcoef,maxconst)<g.mpfr('1e-45'),
        numerical_only=True,decimal_source_not_exact=True,original_equalities=original_rows,implied_equalities=len(eq)-original_rows,
        all_rows_replayed=True,max_coefficient=fmt(maxcoef),max_constant=fmt(maxconst),max_row_l1=fmt(maxsum),peak_row=peakrow,
        formula='For each row: |defect| <= |constant| + row_l1 * max|reduced_coordinate|',
        no_coefficient_cutoff=True,affine_map_nnz=map_nnz,precision_bits=bits)
    write(out/'equality-map-audit.json',report)
    with gzip.open(out/'equality-defect-bounds.json.gz','wt',encoding='utf-8') as stream:json.dump(defects,stream)
    del eq,rhs,defects
    if not report['passed_numerical_redundancy']:raise ArithmeticError('All-row affine-map replay failed; do not launch SDP')
    target=out/'data'
    if not sparse_only:target.mkdir(exist_ok=True)
    numerical=[]
    def save(name,rows,h):
        mr=[];mv=[];cr=[];cv=[];nnz=0
        for i,(row,c) in enumerate(zip(rows,h),1):
            rr,b=transform(row,c)
            for j,v in sorted(rr.items()):mr.append([i,j+1]);mv.append(float(v) if sparse_only else fmt(v))
            if b:cr.append([i]);cv.append(float(b) if sparse_only else fmt(b))
        if sparse_only:
            from scipy import sparse
            positions=np.asarray(mr,dtype=int)
            matrix=sparse.coo_matrix((mv,(positions[:,0]-1,positions[:,1]-1)),shape=(len(rows),len(free))).tocsr() if mr else sparse.csr_matrix((len(rows),len(free)))
            constant=np.zeros(len(rows))
            if cr:constant[np.asarray(cr).ravel()-1]=cv
            numerical.append((matrix,constant));return len(mv)
        common=dict(radius_power=0,beta_power=0)
        write(target/name,dict(rows=len(rows),columns=len(free),
            matrix=[dict(common,positions=mr,values=mv)] if mr else [],
            constant=[dict(common,positions=cr,values=cv)] if cr else []))
        return len(mv)
    # Only a numerical independent-row parameterization is solved. Every
    # omitted equation is replayed above and again at each saved candidate.
    if not sparse_only:write(target/'eq-zero.json',dict(rows=1,columns=len(free),matrix=[],constant=[]))
    reduced_nnz=0
    for i,name in enumerate(meta['PSDFiles'],1):
        rows,h=chunk(name);reduced_nnz+=save(name,rows,h)
        status('transform-retained-PSD-matrices',completed=i,total=len(meta['PSDFiles']),reduced_psd_nnz=reduced_nnz)
    rows,h=chunk('observables.json');save('observables.json',rows,h)
    if sparse_only:
        from scipy import sparse
        O,obs=numerical.pop();G=sparse.vstack([m for m,c in numerical]+[O[0]],format='csr');f=np.concatenate([c for m,c in numerical]+[obs[:1]])
        base=out.parent
        sparse.save_npz(base/'G.npz',G);sparse.save_npz(base/'O.npz',O);np.savez(base/'arrays.npz',f=f,o=obs)
        write(base/'inspection.json',dict(physical=[i for i,j in enumerate(free) if not meta['Labels'][j].startswith('Aux:')],
                    blocks=[dict(dimension=n) for n in meta['Dimensions']+[1]]))
        write(out/'provenance.json',dict(configuration,source_manifest_sha256=hashlib.sha256((data/'manifest.json').read_bytes()).hexdigest(),
                    original_variables=n,reduced_variables=len(free),source_cones=len(meta['Dimensions'])+1,
                    tensors_recomputed=False,physical_constraints_removed=False,new_bounds_accepted=False))
        status('prepared',variables=len(free),cones=len(meta['Dimensions'])+1,affine_map_nnz=map_nnz,reduced_psd_nnz=reduced_nnz)
        return
    newmeta=dict(meta,Variables=len(free),Labels=[meta['Labels'][j] for j in free],EqualityRows=1,
        EqualityFiles=['eq-zero.json'],Source=str(data),SourceDigits=70,ExportDigits=100,
        AffinePrecisionBits=bits,OriginalSourceAuditRequired=True,NoCoefficientCutoff=True,
        EqualityMode='numerical-independent-parameterization-with-all-row-replay')
    write(target/'manifest.json',newmeta)
    for direction in ('lower','upper'):
        texts=(ROOT/f'finiteN-method-20261019/all-auxiliary-completion/{direction}-x.txt').read_text().split()
        (out/f'{direction}-seed.txt').write_text('\n'.join(texts[j] for j in free)+'\n')
    write(out/'provenance.json',dict(source_manifest_sha256=hashlib.sha256((data/'manifest.json').read_bytes()).hexdigest(),
        pivot_coordinates_sha256=hashlib.sha256((prior/'affine-coordinates.npz').read_bytes()).hexdigest(),
        original_variables=n,reduced_variables=len(free),source_cones=len(meta['Dimensions'])+1,
        tensors_recomputed=False,physical_constraints_removed=False,new_bounds_accepted=False))
    status('prepared',variables=len(free),cones=len(meta['Dimensions'])+1,affine_map_nnz=map_nnz,reduced_psd_nnz=reduced_nnz)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--bits',type=int,default=384)
    a=p.parse_args();run(a.output,a.bits)
