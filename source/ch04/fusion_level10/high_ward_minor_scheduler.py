"""Run independent coefficient-minor prerequisites on up to 24 nodes.

This login-side coordinator writes only HOME control and archive files.
Compute workers read the frozen project and write node-local scratch.
Completed P4 minors are reused, and no existing scientific job is changed.
"""
import base64,hashlib,io,json,os,subprocess,time,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
R=Path(os.environ['WARD_DATA_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
B='/rmprog/slurm/v22.05.7/bin/';START=time.monotonic()


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads(path.read_text())
def save(path,data):
    temp=path.with_suffix('.tmp');temp.write_text(json.dumps(data,indent=2));temp.replace(path)
def cmd(args):return subprocess.check_output(args,universal_newlines=True,timeout=12).strip()


def archive(label):
    chunks=[];end=None
    for line in (H/(label+'.stdout')).read_text().splitlines():
        try:d=json.loads(line)
        except ValueError:continue
        if d.get('Type')=='archive-chunk':
            data=base64.b64decode(d['Data']);assert hashlib.sha256(data).hexdigest()==d['SHA256']
            assert d['Offset']==sum(map(len,chunks));chunks.append(data)
        elif d.get('Type')=='complete':end=d
    if end is None:return None
    raw=b''.join(chunks);assert len(raw)==end['ArchiveBytes'] and hashlib.sha256(raw).hexdigest()==end['ArchiveSHA256']
    dest=H/(label+'-complete');dest.mkdir(exist_ok=True);manifest={d['Path']:d for d in end['Files']}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert set(z.namelist())==set(manifest)
        for name in z.namelist():
            path=dest/name;assert path.resolve().is_relative_to(dest.resolve())
            data=z.read(name);rec=manifest[name]
            assert len(data)==rec['Bytes'] and hashlib.sha256(data).hexdigest()==rec['SHA256']
            path.parent.mkdir(parents=True,exist_ok=True)
            if path.exists():assert path.read_bytes()==data
            else:path.write_bytes(data)
    path=H/(label+'-complete.zip')
    if path.exists():assert path.read_bytes()==raw
    else:path.write_bytes(raw)
    return dict(Passed=end['Passed'],Result=end['Result'],ArchiveSHA256=end['ArchiveSHA256'],Directory=str(dest))


def main():
    model=R/'full-generation-20261130/contact-repair-v2/assembled-gram-ward-index.json';index=read(model)
    assert index['Passed'] and index['RealMoments']==6654
    completed={};pending=[];missing=[]
    for case in index['Cases']:
        grade=case['Grade'];tag='-'.join(map(str,grade));m=case['RealMoments']
        if not m or grade==[0,0,0]:continue
        existing=None
        for old in ['240','132','020']:
            marker=H/('minor-'+old+'-v1-submission.json')
            if marker.exists():
                root=Path(read(marker)['OutputRoot']);rec=read(root/'result.json')
                if rec['Grade']==grade:
                    assert rec['Passed'] and sha(root/'minor.json')==rec['MinorSHA256']
                    existing=dict(Passed=True,Grade=grade,Dimension=m,MinorPath=str(root/'minor.json'),MinorSHA256=rec['MinorSHA256'],Reused=True)
                    break
        if existing:completed[tag]=existing;continue
        if not (R/'hermitian-entry-maps'/(tag+'.json')).is_file():missing.append(case);continue
        pending.append(dict(Grade=grade,Dimension=m,Tag=tag))
    pending.sort(key=lambda t:(-t['Dimension'],t['Tag']))
    excluded=set(cmd([B+'sinfo','-h','-N','-p','gnall','-o','%N']).split());assert len(excluded)>=10
    avoid=set()
    for label in ['vertex-remainder-v1','auxiliary-minor-v2']:
        path=H/(label+'-submission.json')
        if path.exists():avoid.add(read(path)['Node'])
    active={};failed={};attempts={};stopped=False
    while pending or active:
        assert time.monotonic()-START<48*3600,'Minor prerequisite deadline exceeded'
        for label,task in list(active.items()):
            proc=task['Process']
            if proc.poll() is None:continue
            result=archive(label)
            if result is None:
                # Allocation failed before computation; reschedule the same
                # grade with a fresh immutable launch label and node choice.
                pending.append(task['Task']);attempts[task['Task']['Tag']]=attempts.get(task['Task']['Tag'],0)+1
            elif result['Passed']:completed[task['Task']['Tag']]=result
            else:failed[task['Task']['Tag']]=result
            active.pop(label)
        pool=[];busy={t['Node'] for t in active.values()}
        for line in cmd([B+'sinfo','-h','-N','-p','cnmix','-o','%N|%t|%C|%e']).splitlines():
            fields=line.split('|')
            try:
                free=int(fields[2].split('/')[1]);mem=int(fields[3])
                if fields[0] not in excluded|avoid|busy and fields[1] in ('idle','mix') and free>=8 and mem>=131072:
                    pool.append((mem,free,fields[0]))
            except (ValueError,IndexError):pass
        pool.sort(reverse=True)
        for mem,free,node in pool[:max(0,24-len(active))]:
            if not pending:break
            task=pending.pop(0);tag=task['Tag'];cpus=min(free,16 if task['Dimension']>=200 else 8,task['Dimension'])
            label='minor-all-v1-'+tag+'-a'+str(attempts.get(tag,0));output=Path('/tmp')/('su3-high-Ward-project-'+label)
            assert not (H/(label+'-submission.json')).exists()
            args=[B+'srun','--immediate=20','--partition=cnmix','--nodes=1','--ntasks=1','--cpus-per-task='+str(cpus),'--mem=1M','--time=24:00:00','--nodelist='+node,'--exclude='+','.join(sorted(excluded)),'--job-name=su3-high-Ward-'+label,'--chdir=/tmp',str(R/'runtime-py311/bin/python'),'-u',str(HERE/'high_ward_minor_relay.py')]
            env=dict(os.environ);env.update(WARD_OUTPUT_ROOT=str(output),WARD_MINOR_GRADE=json.dumps(task['Grade']),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
            with (H/(label+'.stdout')).open('wb') as out,(H/(label+'.stderr')).open('wb') as err:
                proc=subprocess.Popen(args,stdout=out,stderr=err,start_new_session=True,env=env)
            rec=dict(Label=label,PID=proc.pid,Node=node,CPUs=cpus,Task=task,Source=str(HERE),OutputRoot=str(output),ExcludedGnall=True)
            save(H/(label+'-submission.json'),rec);active[label]=dict(rec,Process=proc)
        save(H/'all-minors-progress-v1.json',dict(Seconds=time.monotonic()-START,Active=[{k:v for k,v in t.items() if k!='Process'} for t in active.values()],
             RequestedActiveCPUs=sum(t['CPUs'] for t in active.values()),Completed=completed,Failed=failed,Pending=pending,MissingHermitianMaps=missing,
             ReusedExistingMinors=3,MaxConcurrentNodes=24,MaxCPUsPerLargeGrade=16,WORKWrites=False,NoOtherScientificJobsChanged=True))
        if pending or active:time.sleep(15)
    save(H/'all-minors-result-v1.json',dict(Passed=not failed and not missing,Completed=completed,Failed=failed,Missing=missing,FullHighWardExtensionComplete=False,NewSDPStarted=False))
if __name__=='__main__':
    try:main()
    except Exception:
        save(H/'all-minors-error-v1.json',dict(Error=traceback.format_exc()));raise
