"""Encode available audited source CGs and replay their positive radical gauge.

Every nonzero coefficient is checked. The old physical rows, metrics and
SDP files are read-only. Missing CGs are reported explicitly and are never
treated as zero. Later batches can extend the resulting overlay.
"""
import concurrent.futures,hashlib,importlib.util,json,os,shutil,subprocess,time
from pathlib import Path
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
HERE=Path(__file__).resolve().parent
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads(path.read_text())
def save(path,data):path.write_text(json.dumps(data,separators=(',',':')))
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m


def encode(rec):
    ident=rec['ID'];base=S/'encoded';base.mkdir(exist_ok=True)
    cfg=dict(Stage=str(S),ID=ident,Source=rec['Path'],SourceSHA256=rec['WXFSHA256'],
             EncodedPath=str(base/(ident+'.json')),ReceiptPath=str(base/(ident+'.receipt.json')))
    p=S/(ident+'.task.json');save(p,cfg)
    env=dict(os.environ);env.update(WARD_ENCODE_TASK=str(p),WARD_ENCODE_PROGRAM=str(HERE/'high_ward_vertex_encode.wls'))
    with (base/(ident+'.stdout')).open('wb') as out,(base/(ident+'.stderr')).open('wb') as err:
        proc=subprocess.run(['bash','-lc','module load soft/mathematica/config && exec math -script "$WARD_ENCODE_PROGRAM"'],env=env,stdout=out,stderr=err)
    assert proc.returncode==0,('Exact CG encoding failed',ident,proc.returncode)
    result=read(Path(cfg['ReceiptPath']));assert result['Passed'] and sha(Path(cfg['EncodedPath']))==result['SHA256']
    return rec,Path(cfg['EncodedPath'])


def main():
    start=time.monotonic();S.mkdir(exist_ok=True)
    submission=read(H/'vertex-remainder-v1-submission.json')
    tasks=read(Path(submission['Source'])/'vertex-tasks.json')['Tasks'];needed={t['Key']:t for t in tasks}
    available={}
    for label in ['vertices-snapshot-v1','vertex-fast-v1','vertex-remainder-v1','vertex-paused']:
        root=H/(label+'-complete')
        for rp in (root/'receipts').glob('*.json'):
            rec=read(rp);assert rec['Passed'] and rec['Exact']
            if rec['Key'] not in needed:continue
            assert rec['Vertex']==needed[rec['Key']]['Vertex']
            path=root/'vertices'/(rec['ID']+'.wxf');assert sha(path)==rec['WXFSHA256']
            available[rec['Key']]=dict(rec,Path=str(path))
    assert available
    gate=read(R/'radical-gauge-result.json');gpath=R/'exact-radical-gauge.json'
    assert gate['Passed'] and sha(gpath)==gate['OutputSHA256']
    profiles={(d['Group'],tuple(d['Irrep'])):d['SquareClasses'] for d in read(gpath)['RepresentationComponentProfiles']}
    G=module('source_cg_positive_gauge',R/'materialize-radical-gauge-v2.py')
    Q=module('source_cg_q4',R/'exact-q4-v2.py')
    def bits(primes):
        b=0
        for p in primes:
            if p!=2:b^=1<<p
        return b
    def signature(coefficient):
        values={bits(part['SquareClassPrimes']) for part in coefficient.values() if int(part['Numerator'])}
        assert len(values)==1
        return next(iter(values))
    artifacts=[];checks=0
    workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
    (S/'rationalized').mkdir(exist_ok=True)
    reused=set();prior=H/'vertex-encode-v1-complete'
    if (prior/'result.json').is_file():
        old=read(prior/'result.json');old_index=prior/'vertex-overlay-index.json'
        assert old['Passed'] and sha(old_index)==old['IndexSHA256']
        data=read(old_index);assert data['GaugeSHA256']==gate['OutputSHA256']
        for artifact in data['Artifacts']:
            key=artifact['Key']
            if key not in available:continue
            assert artifact['SourceWXFSHA256']==available[key]['WXFSHA256']
            source=prior/artifact['Path'];assert sha(source)==artifact['OutputSHA256']
            target=S/artifact['Path'];target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(source,target);artifacts.append(artifact);reused.add(key)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        futures=[pool.submit(encode,rec) for key,rec in available.items() if key not in reused]
        for future in concurrent.futures.as_completed(futures):
            rec,path=future.result();d=read(path);v=rec['Vertex']
            assert d['ExactEncodingReplay'] and d['SourceWXFSHA256']==rec['WXFSHA256']
            ha,hb,hc=[profiles[v['Group'],tuple(v[k])] for k in ['A','B','C']]
            aa,bb,cc=[list(map(bits,h)) for h in [ha,hb,hc]]
            catalog=[];ids={};arrays={};chi={};signatures=list(map(signature,d['Catalog']))
            for mu,array in d['Arrays'].items():
                classes={signatures[k-1]^aa[j-1]^bb[l-1]^cc[i-1] for (i,j,l),k in array['Entries']}
                assert len(classes)==1,('Incompatible local square class',rec['Key'],mu)
                value=next(iter(classes));primes=[p for p in range(value.bit_length()) if value>>p&1];chi[mu]=primes;entries=[]
                for (i,j,l),k in array['Entries']:
                    q=G.convert(d['Catalog'][k-1],[ha[j-1],hb[l-1]],[hc[i-1],primes]);Q.from_surd(q)
                    key=json.dumps(q,sort_keys=True)
                    if key not in ids:ids[key]=len(catalog)+1;catalog.append(q)
                    entries.append([[i,j,l],ids[key]]);checks+=1
                arrays[mu]=dict(Shape=array['Shape'],Entries=entries)
            out={k:value for k,value in d.items() if k not in ['Catalog','Arrays','Hash']}
            out.update(Catalog=catalog,Arrays=arrays,InputComponentGauges=[ha,hb],OutputComponentGauge=hc,
                       LocalMultiplicityGauges=chi,ExactPositiveSquareRootReplay=True,
                       CoefficientField='Q(i,sqrt(2))',OrthonormalInEuclideanMetric=False,
                       SourceEncodedSHA256=sha(path),GaugeSHA256=gate['OutputSHA256'])
            target=S/'rationalized'/(rec['ID']+'.json');save(target,out)
            artifacts.append(dict(ID=rec['ID'],Key=rec['Key'],Vertex=v,Path=str(target.relative_to(S)),
                                  OutputSHA256=sha(target),SourceWXFSHA256=rec['WXFSHA256']))
            save(S/'progress.json',dict(Stage='exact-source-CG-gauge',Completed=len(artifacts),Available=len(available),Expected=len(tasks),Checks=checks))
    missing=sorted(set(needed)-set(available))
    save(S/'vertex-overlay-index.json',dict(Passed=True,Artifacts=artifacts,MissingKeys=missing,
         Complete=not missing,Expected=len(tasks),GaugeSHA256=gate['OutputSHA256'],NoPhysicalCoordinateChanged=True))
    save(S/'result.json',dict(Passed=True,Vertices=len(artifacts),ExpectedVertices=len(tasks),MissingKeys=missing,
         Complete=not missing,ExactCoefficientChecks=checks,IndexSHA256=sha(S/'vertex-overlay-index.json'),
         ReusedVerifiedVertices=len(reused),FreshlyEncodedVertices=len(artifacts)-len(reused),
         Workers=workers,NoPhysicalCoordinateChanged=True,NewSDPStarted=False,Seconds=time.monotonic()-start,
         SourceCodeHashes={p.name:sha(p) for p in [R/'materialize-radical-gauge-v2.py',R/'exact-q4-v2.py',R/'modular-encoding.wl',R/'fast-radical-encoding.wl',R/'common-v2.wl']}))
if __name__=='__main__':main()
