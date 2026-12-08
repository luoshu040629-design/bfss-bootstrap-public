import datetime,gzip,hashlib,json,os,pickle,sys,time,traceback
from pathlib import Path
C=json.loads(Path(os.environ['FAST_FORMAL_CONFIG']).read_text());D=Path(C['Directory']);R=Path(C['Root'])
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,v):
    p=D/name;t=p.with_suffix('.tmp');t.write_text(json.dumps(v,indent=2));t.replace(p)
def main():
    for p,sha in C['SourcePins'].items():assert digest(p)==sha
    sys.path.append(C['OriginalSourceDirectory'])
    import su3_formal_facial_reduction_20261125 as facial
    import su3_formal_ward_reduction_20261125 as ward
    from su3_fast_exact_kernel_20261126 import verify_drop_fast
    from su3_full_20261121.vendor.bfss import pairing as Pa
    original=facial.verify_drop;primes=Pa.primes(24)
    facial.verify_drop=lambda block,drop,prime,pivots:verify_drop_fast(block,drop,primes,pivots,fallback=original)
    if C['Mode']=='full':
        import su3_formal_reduction_worker_20261125 as worker
        worker.run(C)
        summary=json.loads((D/'summary.json').read_text());summary['KernelProofMethod']='modular column-relation candidates, exact four-component arithmetic, nonzero modular minor'
        save('summary.json',summary);return
    cur=json.loads((R/'reconstructed-pencil-20261125/current-state.json').read_text())
    assert cur['Complete'] and digest(cur['Artifact'])==cur['SHA256']
    with gzip.open(cur['Artifact'],'rb') as f:pencil=pickle.load(f)
    formal=ward.eliminate_formal_ward(pencil)
    frames=[b for b in formal['Blocks'] if b['Frame']==C['PilotFrame']];assert len(frames)==1
    formal=dict(formal,Blocks=frames);start=time.monotonic()
    def report(**extra):save('progress.json',dict(Time=datetime.datetime.now().isoformat(),Phase='pilot-common-kernel',**extra))
    reduced=facial.reduce_formal_pencil(formal,primes[:2],report)
    proof=reduced['CommonKernelProofs'][0];assert proof['Passed']
    path=D/'pilot-reduced.pkl.gz'
    with gzip.open(path,'wb') as f:pickle.dump(reduced,f,protocol=4)
    summary=dict(Passed=True,Scope='one reconstructed formal Gram pencil',Frame=C['PilotFrame'],Seconds=time.monotonic()-start,
        InputRows=proof['InputRows'],OutputRows=proof['OutputRows'],KernelDimensionExact=proof['KernelDimensionExact'],
        ExactColumnRelations=proof.get('ExactScalarColumnRelationsChecked'),AllMatricesChecked=proof.get('AllCoefficientMatricesChecked'),
        CandidatePrimes=proof.get('CandidatePrimes'),Artifact=str(path),SHA256=digest(path),SourcePins=C['SourcePins'],
        OriginalOperatorIdentitiesProven=False,PhysicalWardAdmissionProven=False,SDPReady=False)
    save('pilot-summary.json',summary);print(json.dumps(summary),flush=True)
if __name__=='__main__':
    try:main()
    except Exception:save('failure.json',dict(Error=traceback.format_exc()));raise
