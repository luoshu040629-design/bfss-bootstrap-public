"""Cache full Gram forms modulo primes, preserving both Hermitian parts.

These are input-construction data. No reconstructed rank, SDP solution, or
acceptance of the pending Ward/domain checks is asserted by this worker.
"""
from fractions import Fraction as Fr
import gzip,hashlib,json,os,pickle,sys,time,traceback
from pathlib import Path
import numpy as np
from su3_full_20261121 import basis as B,pairing as Pa

def atomic(path,data):
    temporary=path.with_name(path.name+'.%d.tmp'%os.getpid())
    temporary.write_text(json.dumps(data,indent=2));temporary.replace(path)


def calibration():
    # Coordinate scaling affects quantum contractions, not representation frames.
    for k in 'xpf':B.action()[k]['pair']=[(a/3,b/3) for a,b in B.action()[k]['pair']]
    h={((18,),(),()):B.Z1};irr=Pa.Irrep((1,1,2,0,0,0),h);x=irr.components(h)
    p=irr.components({((),(18,),()):B.Z1})
    xp={}
    for (D,_),xx,pp in zip(irr.comps,x,p):
        for m,q in Pa.star(Pa.dagger(xx),pp).items():
            old=xp.get(m,B.Z0);xp[m]=B.zadd(old,(q[0]/D,q[1]/D))
    assert xp[((),(),())]==(Fr(0),Fr(12))
    f={ ((),(),(47,)): B.Z1 };fi=Pa.Irrep((1,1,1,1,1,1),f)
    fc=fi.components(f);norm={}
    for (D,_),ff in zip(fi.comps,fc):
        for m,q in Pa.star(Pa.dagger(ff),ff).items():
            old=norm.get(m,B.Z0);norm[m]=B.zadd(old,(q[0]/D,q[1]/D))
    norm={m:q for m,q in norm.items() if q!=B.Z0}
    assert norm=={((),(),()):(Fr(64,3),Fr(0))}
    functional=Pa.Functionals(Pa.primes(1)[0],8,20261121)
    pairing=Pa.Pairing([[Pa.dagger(p) for p in fc]],[fc],fi)
    projected=pairing.evaluate(functional)
    assert (projected==64*pow(3,-1,functional.p)%functional.p).all()
    return dict(N=3,hbar='1/3',SummedXPConstant='12 i',SummedFermionNorm='64/3',
                CliffordAndCanonicalNormalizationCheckedExactly=True)


def main():
    import resource
    import threading
    stage=Path(__file__).resolve().parent;root=stage.parent;source=root/'source-stage'
    manifest=json.loads((stage/'manifest.json').read_text());job=os.environ['SLURM_JOB_ID']
    def progress(phase,**kw):
        atomic(stage/'workers'/(job+'.json'),dict(JobID=job,Phase=phase,
                  PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**kw))
    stop=threading.Event()
    def heartbeat():
        while not stop.is_set():
            try:
                st=Path('/proc/self/stat').read_text().split()
                atomic(stage/'heartbeats'/(job+'.json'),dict(JobID=job,Time=time.time(),
                    PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                    CpuSeconds=(int(st[13])+int(st[14]))/os.sysconf('SC_CLK_TCK')))
            except Exception:pass
            stop.wait(15)
    threading.Thread(target=heartbeat,daemon=True).start()
    progress('calibrating-normalized-quantum-algebra')
    atomic(stage/'calibration'/(job+'.json'),calibration())
    while True:
        pending=0;worked=False
        for task in manifest['tasks']:
            key=task['id'];output=stage/'completed'/(key+'.json');failure=stage/'failures'/(key+'.json')
            if output.exists() or failure.exists():continue
            pending+=1;frameid=task['frame_id']
            if not (source/'completed'/(frameid+'.json')).exists():continue
            claim=stage/'claims'/(key+'.json')
            try:
                with claim.open('x') as f:json.dump(dict(JobID=job,Task=task),f)
            except FileExistsError:continue
            worked=True;started=time.monotonic();progress('loading-exact-irrep-frame',Task=task)
            try:
                framefile=source/'frames'/(frameid+'.pkl.gz')
                with gzip.open(framefile,'rb') as f:raw=f.read()
                proof=json.loads((source/'completed'/(frameid+'.json')).read_text())
                assert hashlib.sha256(raw).hexdigest()==proof['result']['pickle_sha256']
                frame=pickle.loads(raw);irr=frame['irrep'];rows=[];polys=[]
                for t in manifest['basis_tasks']:
                    if t['weight']!=task['weight']:continue
                    with gzip.open(root/'sectors'/(t['id']+'.json.gz'),'rt') as f:data=json.load(f)
                    for i,v in enumerate(data['vectors']):
                        rows.append(dict(Sector=t['id'],Index=i,Grade=t['grade']))
                        polys.append({tuple(map(tuple,data['monomials'][int(j)])):(Fr(q[0]),Fr(q[1])) for j,q in v.items()})
                assert len(rows)==task['order']
                progress('lowering-all-rows',Task=task,Rows=len(rows),Dimension=len(irr.nodes))
                component_cache=stage/'component-cache'/(key+'.pkl.gz')
                if component_cache.exists():
                    with gzip.open(component_cache,'rb') as f:components=pickle.load(f)
                    progress('loaded-persistent-components',Task=task)
                else:
                    components=[irr.components(p) for p in polys]
                    temporary=component_cache.with_name(component_cache.name+'.%d.tmp'%os.getpid())
                    with gzip.open(temporary,'wb') as f:pickle.dump(components,f,protocol=4)
                    temporary.replace(component_cache)
                    progress('saved-persistent-components',Task=task)
                daggers=[[Pa.dagger(p) for p in copy] for copy in components]
                progress('building-all-Weyl-Clifford-contraction-channels',Task=task)
                pair=Pa.Pairing(daggers,components,irr)
                del components,daggers
                projected=[]
                entry_count=len(rows)*(len(rows)+1)//2
                functionals=min(2048,max(128,2*entry_count+64))
                for prime_index,prime in enumerate(Pa.primes(3)):
                    fun=Pa.Functionals(prime,functionals,20261121)
                    progress('projecting-complete-Gram-block',Task=task,Prime=prime[0],Functionals=functionals)
                    values=pair.evaluate(fun)
                    inv2=pow(2,-1,prime[0]);inv2i=pow(2*prime[1],-1,prime[0]);packed=[]
                    for i in range(len(rows)):
                        for j in range(i,len(rows)):
                            packed.append(np.stack(((values[i,j]+values[j,i])*inv2%prime[0],
                                                    (values[i,j]-values[j,i])*inv2i%prime[0])))
                    array=np.asarray(packed,dtype=np.int32)
                    path=stage/'projections'/(key+'.prime%d.npy'%prime_index);temporary=path.with_suffix('.tmp')
                    with temporary.open('wb') as f:np.save(f,array,allow_pickle=False)
                    temporary.replace(path)
                    projected.append(dict(Shape=list(array.shape),Prime=list(prime),
                                          DataSHA256=hashlib.sha256(path.read_bytes()).hexdigest()))
                atomic(output,dict(JobID=job,Task=task,Rows=rows,Projections=projected,Seconds=time.monotonic()-started,
                     Functionals=functionals,AdaptiveFunctionals=True,ComponentCache=str(component_cache.name),
                     CompleteHermitianRealAndImaginaryPartsPreserved=True,
                     InputSHA256=manifest['input_sha256'],PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                     ExactRankOrAffineReconstructionCertified=False))
                claim.unlink();progress('projection-complete',Task=task)
                del pair,values,polys,irr,frame,array,packed,raw
            except Exception:
                atomic(failure,dict(JobID=job,Task=task,Error=traceback.format_exc()))
                progress('projection-failed',Task=task,Error=traceback.format_exc()[-1200:])
        if pending==0:break
        if not worked:progress('waiting-for-other-frames-or-workers');time.sleep(30)
    progress('worker-finished')
    stop.set()


if __name__=='__main__':main()
