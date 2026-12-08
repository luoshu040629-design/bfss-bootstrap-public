"""Finish independent future Ward frames; original family workers stay active."""
import gc,hashlib,importlib.util,json,os,time,traceback
from pathlib import Path
import numpy as np
R=Path(os.environ['SU3_ROOT']);S=R/'ward-input-stage-20261124'
C=json.loads(Path(os.environ['WARD_ASSEMBLY_CONFIG']).read_text())
FAMILY=C['Family'];FRAME=C['Frame'];JOB=os.environ.get('SLURM_JOB_ID','local')
os.environ['WARD_FAMILY']=FAMILY
SOURCE_SHA='466ff2fb132439abcae24bb783ea35bb6ac5cf396918a5baf18e3ad6b2f8adcd'
path=S/('project-'+SOURCE_SHA[:12]+'.py');assert hashlib.sha256(path.read_bytes()).hexdigest()==SOURCE_SHA
spec=importlib.util.spec_from_file_location('frozen_ward_projection',path)
b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
WORK=S/'prime-assemblers'/C['ID'];CHUNKS=S/'frame-helpers'/C['TargetID'];K=2048;SEED=20261121;WIDTH=32

def report(phase,**kw):
    b.save(WORK/'progress.json',dict(Time=b.datetime.datetime.now().isoformat(),JobID=JOB,
           Family=FAMILY,Frame=FRAME,Phase=phase,PeakRSSKiB=b.resource.getrusage(b.resource.RUSAGE_SELF).ru_maxrss,**kw))

def memo(pair,fun):
    undo=[]
    for item in (pair.L,pair.R):
        original=item.prepare;cache=[]
        def prepared(f,c,original=original,cache=cache):
            assert f is fun
            if not cache:cache.append(original(f,c))
            return cache[0]
        undo.append((item,original));item.prepare=prepared
    return undo

def put_array(p,a):
    tmp=p.with_name(p.name+'.'+JOB+'.tmp')
    with tmp.open('wb') as f:np.save(f,a,allow_pickle=False)
    tmp.replace(p)

def main():
    WORK.mkdir(parents=True,exist_ok=True);verify=False
    assert C['PrimeIndices'] and all(pi in (0,1,2) for pi in C['PrimeIndices'])
    inv=json.loads((S/'inventories'/(FAMILY+'.json')).read_text())
    for rel,sha in inv['PublicSourceSHA256'].items():assert b.digest(R/'source-stage/su3_full_20261121'/rel)==sha
    assert b.digest(R/'source-stage/physical-probes/16723412.pkl.gz')==inv['PhysicalSourceSHA256']
    for kind in 'xpf':b.B.action()[kind]['pair']=[(a/3,v/3) for a,v in b.B.action()[kind]['pair']]
    metas=[json.loads(p.read_text()) for p in sorted((S/'nulls').glob(FAMILY+'-*.json'))]
    metas=[m for m in metas if m['TargetFrame']==FRAME];assert metas
    forms=[]
    for ci,m in enumerate(metas):
        assert m['HighestWeightCheckedExactly'] and m['OrderedProduct']=='X star N'
        for row in m['WardRows']:
            forms.append(dict(NullIndex=ci,NullKey=m['Key'],RowIndex=row['Index'],RowKey=row['RowKey'],
                              PublicL8TruncationCompatible=row['PublicL8TruncationCompatible'],DomainAdmitted=False))
    signature=hashlib.sha256(json.dumps(dict(Frame=FRAME,Forms=forms,Nulls=[(m['Key'],m['FileSHA256']) for m in metas],
                       Seed=SEED,Packing=['Re','ReSqrt2','Im','ImSqrt2']),sort_keys=True).encode()).hexdigest()
    directory=S/'projections'/(FAMILY+'-'+FRAME);directory.mkdir(exist_ok=True)
    label=directory/'labels.json'
    if label.exists():assert json.loads(label.read_text())['Signature']==signature
    else:
        assert not verify
        b.save(label,dict(Signature=signature,Frame=FRAME,Family=FAMILY,Forms=forms,DomainAdmissionPending=True,SDPReady=False))
    def read_final(pi):
        p=directory/('prime-%d-K2048.npy'%pi);m=json.loads(p.with_suffix('.json').read_text())
        assert m['Signature']==signature and m['SHA256']==b.digest(p)
        a=np.load(p,allow_pickle=False);assert a.shape==(len(forms),4,K) and a.dtype==np.int32
        return a
    todo=sorted(set(C['PrimeIndices']))
    comparisons=0
    for pi in todo:
        started=time.monotonic();prime=b.Pa.primes(3)[pi];fun=b.Pa.Functionals(prime,K,SEED);p,ip=fun.p,fun.ip
        undo=[];array=np.empty((len(forms),4,K),dtype=np.int32)
        try:
            for lo in range(0,K,WIDTH):
                hi=lo+WIDTH;chunk=CHUNKS/('p%d-%04d.npy'%(pi,lo));marker=chunk.with_suffix('.json')
                assert marker.exists() and chunk.exists(), 'Missing shared chunk: '+str(chunk)
                m=json.loads(marker.read_text())
                assert m['Signature']==signature and m['SHA256']==b.digest(chunk)
                assert m['PrimeIndex']==pi and m['Range']==[lo,hi]
                value=np.load(chunk,allow_pickle=False)
                assert value.dtype==np.int32 and not np.any(value<0) and not np.any(value>=p)
                comparisons+=value.size
                assert value.shape==(len(forms),4,WIDTH);array[:,:,lo:hi]=value
        finally:
            for item,original in undo:item.prepare=original
            del undo;gc.collect()
        if not verify:
            final=directory/('prime-%d-K2048.npy'%pi)
            if final.with_suffix('.json').exists():assert np.array_equal(array,read_final(pi))
            else:
                assert not C.get('ReadOnly',False), 'Read-only pilot needs existing complete prime'
                put_array(final,array);b.save(final.with_suffix('.json'),dict(Signature=signature,PrimeIndex=pi,Prime=prime,K=K,Seed=SEED,
                     Shape=list(array.shape),SHA256=b.digest(final),Seconds=time.monotonic()-started,DomainAdmissionPending=True,SDPReady=False))
    result=dict(JobID=JOB,Complete=True,Config=C,ComparedComponents=comparisons,Signature=signature,
                CompletedPrimes=todo,SharedChunkDirectory=str(CHUNKS),ReadOnly=C.get('ReadOnly',False),PublicSourceUnchanged=True,DomainAdmissionPending=True,SDPReady=False)
    b.save(WORK/'summary.json',result);report('prime-assembly-complete',ComparedComponents=comparisons)

if __name__=='__main__':
    try:main()
    except Exception:
        b.save(WORK/'failure.json',dict(JobID=JOB,Error=traceback.format_exc()));raise
