"""Compute the eight queued P4 components alongside the original eight.

Use the original immutable module and fingerprints. Only after its first
eight exact checkpoints exist may the original allocation be stopped; this
prevents it from repeating helper work while retaining completed results.
"""
import hashlib,importlib.util,json,multiprocessing,os,sys,threading,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent
OWN=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
B='/rmprog/slurm/v22.05.7/bin/';M=None

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def own_save(name,data):
    p=OWN/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data,indent=2));t.replace(p)
def original_queue():
    import subprocess
    rows=subprocess.check_output([B+'squeue','-h','-u','yangzhenb','-o','%i|%j|%T'],universal_newlines=True,timeout=12).splitlines()
    found=[row.split('|',1)[1] for row in rows if row.split('|',1)[0]=='17331002'];assert len(found)<=1
    result=found[0] if found else ''
    if result:assert result.startswith('su3-high-Ward-p4-parallel|')
    return result

def coordinate(stop,fingerprint):
    import subprocess
    while not stop.wait(2):
        try:
            receipts=[]
            for i in range(8):
                path=M.S/('part-%02d-receipt.json'%i)
                if path.exists():
                    d=json.loads(path.read_text());assert d['Passed'] and d['InputFingerprint']==fingerprint
                    assert sha(M.S/('part-%02d.json.gz'%i))==d['OutputSHA256']
                    receipts.append(d)
            if len(receipts)==8:
                q=original_queue()
                if q and not (M.S/'result.json').is_file():
                    p=subprocess.run([B+'scancel','17331002'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,timeout=12)
                    assert p.returncode==0,p.stderr
                    own_save('original-allocation-transferred.json',dict(OriginalJobID='17331002',
                        CompletedOriginalComponents=8,CompletedOriginalDataRetained=True,
                        UnrelatedJobsChanged=False,Reason='All first-eight checkpoints complete; helper allocation owns the remaining eight'))
                return
        except Exception:
            own_save('coordination-error.json',dict(Error=traceback.format_exc()))
            return

def main():
    global M
    OWN.mkdir(parents=True,exist_ok=True)
    original=json.loads((H/'p4-parallel-submission-v2.json').read_text())
    source=Path(original['Source']);target=Path(original['OutputRoot'])
    assert source.name=='source-3068bc97393f' and target.name=='3068bc97393f'
    assert source.parent==H and target.parent.name=='SU3-high-ward-continuation-20261209'
    manifest=json.loads((target/'manifest.json').read_text())
    assert sha(source/'high_ward_p4_parallel.py')==manifest['InputHashes']['Code']
    assert sha(source/'high_ward_frozen_sources.py')==manifest['InputHashes']['Loader']
    os.environ['WARD_OUTPUT_ROOT']=str(target);sys.path.insert(0,str(source))
    spec=importlib.util.spec_from_file_location('high_ward_p4_parallel',source/'high_ward_p4_parallel.py')
    M=importlib.util.module_from_spec(spec);sys.modules[spec.name]=M;spec.loader.exec_module(M)
    kernel,W,Q,vertices,cfg=M.initialize();fingerprint=manifest['InputFingerprint']
    terms=M.coupling('spin',[0,0,0,1],[0,0,0,1],[0,0,0,0],0);assert len(terms)==16
    tasks=[(i,a,b,list(map(str,c)),fingerprint) for i,(a,b,c) in enumerate(terms)]
    allocated=int(os.environ.get('SLURM_CPUS_PER_TASK','1'))
    available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))//1024**2
    workers=min(8,allocated,max(0,(available-24)//12));assert workers>=1
    # Keep progress from both allocations distinguishable; immutable component
    # payloads and receipts use the original shared checkpoint directory.
    base_save=M.save
    def save_redirect(path,data):
        if path.name.startswith('part-') and path.name.endswith('-progress.json'):path=OWN/path.name
        base_save(path,data)
    M.save=save_redirect
    own_save('progress.json',dict(Stage='helper-components-starting',Workers=workers,
        Components=list(range(8,16)),OriginalComponentsRetained=list(range(8)),SharedOutput=str(target),
        InputFingerprint=fingerprint,JobID=os.environ.get('SLURM_JOB_ID')))
    stop=threading.Event()
    with multiprocessing.get_context('fork').Pool(workers) as pool:
        thread=threading.Thread(target=coordinate,args=(stop,fingerprint),daemon=True);thread.start()
        done=[]
        for result in pool.imap_unordered(M.part_task,tasks[8:],chunksize=1):
            done.append(result)
            own_save('progress.json',dict(Stage='helper-component-brackets',Completed=len(done),
                Workers=workers,Receipts=done,SharedOutput=str(target)))
        while True:
            missing=[i for i in range(8) if not (target/('part-%02d-receipt.json'%i)).is_file()]
            if not missing:break
            if not original_queue():
                for result in pool.imap_unordered(M.part_task,[tasks[i] for i in missing],chunksize=1):
                    own_save('recovered-original-component.json',result)
                break
            time.sleep(2)
        stop.set();thread.join(timeout=15)
    result=target/'result.json'
    # Ensure no second parent can still write the same final candidate file.
    if original_queue() and not result.is_file():
        import subprocess
        for i in range(8):
            d=json.loads((target/('part-%02d-receipt.json'%i)).read_text())
            assert d['InputFingerprint']==fingerprint and sha(target/('part-%02d.json.gz'%i))==d['OutputSHA256']
        p=subprocess.run([B+'scancel','17331002'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,timeout=12)
        assert p.returncode==0,p.stderr
        deadline=time.monotonic()+120
        while original_queue():
            assert time.monotonic()<deadline,'Original allocation has not stopped'
            time.sleep(2)
    if not result.is_file():M.construct()
    d=json.loads(result.read_text());assert d['Passed']
    own_save('result.json',dict(Passed=True,OriginalCheckpointDirectory=str(target),OriginalResult=d,
        OriginalResultSHA256=sha(result),AdditionalWorkers=workers,AllComponentsReusedOrCompleted=True))
    print(json.dumps(dict(Passed=True,Directory=str(target),Terms=d['Terms'])),flush=True)

if __name__=='__main__':
    try:main()
    except Exception:
        if OWN.is_dir():own_save('error.json',dict(Error=traceback.format_exc()))
        raise
