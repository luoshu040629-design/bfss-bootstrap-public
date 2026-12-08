"""Project cached Ward forms with the public four-component packing convention.

Does not regenerate Gram blocks. Formal projections are not admission of the
Ward equations; domain and custom-truncation decisions remain separate.
"""
import datetime,gzip,hashlib,json,os,pickle,resource,time,traceback
from pathlib import Path
import numpy as np
from su3_full_20261121 import basis as B,pairing as Pa

R=Path(os.environ['SU3_ROOT']);S=R/'ward-input-stage-20261124'
FAMILY=os.environ['WARD_FAMILY'];JOB=os.environ.get('SLURM_JOB_ID','local')
K=int(os.environ.get('WARD_FUNCTIONALS','2048'))
INDICES=[int(x) for x in os.environ.get('WARD_PRIME_INDICES','0,1,2').split(',')]
SEED=20261121

def save(p,d):
    p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_name(p.name+'.'+JOB+'.tmp')
    tmp.write_text(json.dumps(d,indent=2));tmp.replace(p)
def dump(p,d):
    p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_name(p.name+'.'+JOB+'.tmp')
    with gzip.open(tmp,'wb') as f:pickle.dump(d,f,protocol=4)
    tmp.replace(p)
def read(p):
    with gzip.open(p,'rb') as f:return pickle.load(f)
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
def report(phase,**extra):
    d=dict(Time=datetime.datetime.now().isoformat(),JobID=JOB,Family=FAMILY,Phase=phase,
           K=K,PrimeIndices=INDICES,PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**extra)
    save(S/'projection-workers'/(FAMILY+'.json'),d);print(json.dumps(d),flush=True)

def main():
    assert (S/(FAMILY+'-summary.json')).is_file(),'Ward generator has not finished'
    report('loading-formal-Ward-index')
    inventory=json.loads((S/'inventories'/(FAMILY+'.json')).read_text())
    for rel,sha in inventory['PublicSourceSHA256'].items():
        assert digest(R/'source-stage/su3_full_20261121'/rel)==sha,rel
    assert digest(R/'source-stage/physical-probes/16723412.pkl.gz')==inventory['PhysicalSourceSHA256']
    for kind in 'xpf':B.action()[kind]['pair']=[(a/3,b/3) for a,b in B.action()[kind]['pair']]
    manifest=json.loads((R/'partial146-modular-stage/manifest.json').read_text())
    tasks={x['frame_id']:x for x in manifest['tasks']}
    groups={}
    for path in sorted((S/'nulls').glob(FAMILY+'-*.json')):
        meta=json.loads(path.read_text())
        assert meta['HighestWeightCheckedExactly'] and meta['OrderedProduct']=='X star N'
        groups.setdefault(meta['TargetFrame'],[]).append(meta)
    total_forms=0;ps=Pa.primes(max(INDICES)+1)
    for frameid,metas in sorted(groups.items()):
        n=tasks[frameid]['order'];forms=[]
        for ci,meta in enumerate(metas):
            for row in meta['WardRows']:
                forms.append(dict(NullIndex=ci,NullKey=meta['Key'],RowIndex=row['Index'],RowKey=row['RowKey'],
                                  PublicL8TruncationCompatible=row['PublicL8TruncationCompatible'],DomainAdmitted=False))
        total_forms+=len(forms)
        signature=hashlib.sha256(json.dumps({'Frame':frameid,'Forms':forms,'Nulls':[(m['Key'],m['FileSHA256']) for m in metas],
                                           'Seed':SEED,'Packing':['Re','ReSqrt2','Im','ImSqrt2']},sort_keys=True).encode()).hexdigest()
        directory=S/'projections'/(FAMILY+'-'+frameid);directory.mkdir(parents=True,exist_ok=True)
        label_path=directory/'labels.json'
        if label_path.exists():assert json.loads(label_path.read_text())['Signature']==signature
        else:save(label_path,dict(Signature=signature,Frame=frameid,Family=FAMILY,Forms=forms,DomainAdmissionPending=True,SDPReady=False))
        todo=[]
        for pi in INDICES:
            done=directory/('prime-%d-K%d.json'%(pi,K));data=directory/('prime-%d-K%d.npy'%(pi,K))
            if done.exists() and data.exists():
                d=json.loads(done.read_text());assert d['Signature']==signature and d['SHA256']==digest(data)
            else:todo.append(pi)
        if not todo:continue
        report('loading-shared-components',Frame=frameid,Forms=len(forms),Nulls=len(metas))
        irrep=read(R/'source-stage/frames'/(frameid+'.pkl.gz'))['irrep']
        left=read(R/'gram-stage/component-cache'/('gram-'+frameid+'.pkl.gz'));assert len(left)==n
        right=[]
        for meta in metas:
            npth=S/'nulls'/(meta['Key']+'.pkl.gz');assert digest(npth)==meta['FileSHA256']
            cache=S/'null-components'/(meta['Key']+'-'+meta['FileSHA256'][:16]+'.pkl.gz')
            if cache.exists():parts=read(cache)
            else:
                null=read(npth)
                report('lowering-null-components',Frame=frameid,Null=meta['Key'],Terms=meta['PartsTerms'])
                parts=[irrep.components(p) if p else [{} for _ in irrep.comps] for p in null['Parts']]
                dump(cache,parts)
            right.extend(parts)
        report('building-Ward-pairings',Frame=frameid,Rows=n,NullParts=len(right))
        forward=Pa.Pairing([[Pa.dagger(p) for p in c] for c in left],right,irrep)
        reverse=Pa.Pairing([[Pa.dagger(p) for p in c] for c in right],left,irrep)
        del left,right
        for pi in todo:
            started=time.monotonic();fun=Pa.Functionals(ps[pi],K,SEED);p,ip=fun.p,fun.ip
            inv2=pow(2,-1,p);inv2i=pow(2*ip,-1,p)
            array=np.empty((len(forms),4,K),dtype=np.int32)
            for lo in range(0,K,1024):
                hi=min(K,lo+1024);js=range(lo,hi)
                report('projecting-Ward-forms',Frame=frameid,PrimeIndex=pi,Functionals=[lo,hi],Forms=len(forms))
                a=forward.evaluate(fun,js);b=reverse.evaluate(fun,js)
                for fi,f in enumerate(forms):
                    i=f['RowIndex'];c=2*f['NullIndex']
                    array[fi,:,lo:hi]=np.stack(((a[i,c]+b[c,i])*inv2%p,
                        (a[i,c+1]+b[c+1,i])*inv2%p,(a[i,c]-b[c,i])*inv2i%p,
                        (a[i,c+1]-b[c+1,i])*inv2i%p))
            path=directory/('prime-%d-K%d.npy'%(pi,K));tmp=path.with_name(path.name+'.'+JOB+'.tmp')
            with tmp.open('wb') as f:np.save(f,array,allow_pickle=False)
            tmp.replace(path)
            save(directory/('prime-%d-K%d.json'%(pi,K)),dict(Signature=signature,PrimeIndex=pi,Prime=ps[pi],K=K,
                 Seed=SEED,Shape=list(array.shape),SHA256=digest(path),Seconds=time.monotonic()-started,
                 DomainAdmissionPending=True,SDPReady=False))
            report('Ward-prime-complete',Frame=frameid,PrimeIndex=pi,Seconds=time.monotonic()-started)
        del forward,reverse,irrep
    save(S/(FAMILY+'-projection-summary.json'),dict(Family=FAMILY,Frames=len(groups),Forms=total_forms,
          K=K,PrimeIndices=INDICES,DomainAdmissionPending=True,SDPReady=False))
    report('formal-Ward-projections-complete',Frames=len(groups),Forms=total_forms,DomainAdmissionPending=True,SDPReady=False)

if __name__=='__main__':
    try:main()
    except Exception:
        error=traceback.format_exc();save(S/'projection-failures'/(FAMILY+'.json'),dict(JobID=JOB,Error=error))
        report('failed',Error=error);raise
