"""Generate SU(3) Ward null multiplets using the frozen public construction.

This is independent of Gram projection. It preserves the ordered product X*N,
uses cached SU(3) frames and components, and keeps rational/sqrt(2) parts.
Formal candidates are NOT admitted to an SDP until the domain/truncation and
normalization checks in admission.json are satisfied. In particular no SU(2)
valley cutoff is silently asserted for SU(3).
"""
import datetime, gzip, hashlib, json, os, pickle, resource, time, traceback
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from su3_full_20261121 import basis as B, pairing as Pa
from su3_full_20261121.vendor.bfss.basis import grade_level

ROOT=Path(os.environ['SU3_ROOT'])
STAGE=ROOT/'ward-input-stage-20261124'
NAME=os.environ['WARD_FAMILY']
JOB=os.environ.get('SLURM_JOB_ID','local')
SINGLET=(0,0,0,0,0,0)
WEIGHTS={'H':SINGLET,'gauss':(1,1,0,0,0,0),'J':(0,0,2,2,0,0),'Q':(0,0,1,1,1,1)}
SHIFTS={'H':2,'gauss':6,'J':6,'Q':1}
SOURCE_PINS={
 'basis.py':'5ce9cff79798a2bdc71084c815908a3a63940eaeab98bad2c03c0faa7f6952e9',
 'pairing.py':'664fdf6d6f4055dfd04a649a2cff920f0bac617612cd65d806e98f46a4f36550',
 'physical_model.py':'d4171c4614404a9df0105c0da3e6219db7c859f4647e098a02fa322485ccbf6c',
 'vendor/bfss/moments.py':'d577aa69282cd98030ef8f472ba20610413cda3fe7a89236c50f45c2876ff156',
 'vendor/bfss/reduction.py':'a2d4a7b36716fa2c8905404a881c8f404ee7a51afd9d226e04f015d4f0d87b1d'}

def save(path,doc):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.%s.tmp'%JOB)
    temp.write_text(json.dumps(doc,indent=2));temp.replace(path)

def dump(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.%s.tmp'%JOB)
    with gzip.open(temp,'wb') as f:pickle.dump(obj,f,protocol=4)
    temp.replace(path)

def read(path):
    with gzip.open(path,'rb') as f:return pickle.load(f)

def report(phase,**extra):
    doc=dict(Time=datetime.datetime.now().isoformat(),JobID=JOB,Family=NAME,Phase=phase,
             PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**extra)
    save(STAGE/'workers'/(NAME+'.json'),doc)
    print(json.dumps(doc),flush=True)

def inventory():
    manifest=json.loads((ROOT/'partial146-modular-stage/manifest.json').read_text())
    rows={};frames={}
    for task in manifest['tasks']:
        lam=tuple(task['weight']);fr=task['frame_id'];frames[lam]=fr;rr=[]
        for bt in task['basis_tasks']:
            if tuple(bt['weight'])!=lam:continue
            sid=bt['id']
            # The existing component cache already follows this manifest order.
            # Do not reconstruct every highest-weight polynomial a second time;
            # only selected X component lists will be loaded below.
            assert (ROOT/'sectors'/(sid+'.json.gz')).is_file(),sid
            for vi in range(bt['multiplicity']):
                rr.append(dict(Key=sid+'-v%d'%vi,Frame=fr,Lam=lam,Grade=tuple(bt['grade']),
                               Level=grade_level(tuple(bt['grade'])),Index=len(rr)))
        assert len(rr)==task['order'],fr
        rows[lam]=rr
    assert len(rows)==146
    return rows,frames

def main():
    assert NAME in WEIGHTS
    for sub in ('workers','completed','failures','nulls','cache','inventories'): (STAGE/sub).mkdir(parents=True,exist_ok=True)
    report('verifying-frozen-source')
    for relative,sha in SOURCE_PINS.items():
        assert hashlib.sha256((ROOT/'source-stage/su3_full_20261121'/relative).read_bytes()).hexdigest()==sha,relative
    # Identical to the running Gram projection convention; source generators are
    # stored separately and their normalization admission remains explicit.
    for kind in 'xpf':B.action()[kind]['pair']=[(a/3,b/3) for a,b in B.action()[kind]['pair']]
    report('loading-cached-row-inventory')
    rows,frames=inventory()
    probe=ROOT/'source-stage/physical-probes/16723412.pkl.gz'
    special=read(probe);parts=special[NAME];nu=WEIGHTS[NAME]
    for part in parts:
        assert all(B.weight_of(m)==nu for m in part)
        assert all(not B.derive(part,E) for E in B.action()['raise'])
    ln=max(grade_level(tuple(map(len,m))) for part in parts for m in part)
    # Generate a superset covering the custom 8+ row set (which includes theta^3
    # at weighted level 9), while recording the unchanged public L=8 rule.
    xs=[x for rr in rows.values() for x in rr if x['Level']+ln<=9 or
        (x['Lam']==SINGLET and x['Grade'][1:]==(0,0))]
    xs.sort(key=lambda x:(x['Level'],x['Key']))
    inv={'Family':NAME,'GeneratorLevel':ln,'GeneratorWeight':nu,'GramBlocks':146,
         'Rows':sum(map(len,rows.values())),'XTasks':[{k:v for k,v in x.items() if k!='Poly'} for x in xs],
         'PublicSourceSHA256':SOURCE_PINS,'PhysicalSourceSHA256':hashlib.sha256(probe.read_bytes()).hexdigest(),
         'PublicSourceCommit':'96b19b1fef98486e43bc2527604966c86afd7ca7',
         'FormalCandidatesOnly':True,'DomainAdmissionPending':True,'SDPReady':False}
    save(STAGE/'inventories'/(NAME+'.json'),inv)

    @lru_cache(None)
    def frame(lam):return read(ROOT/'source-stage/frames'/(frames[lam]+'.pkl.gz'))['irrep']
    @lru_cache(3)
    def cached_components(lam):return read(ROOT/'gram-stage/component-cache'/('gram-'+frames[lam]+'.pkl.gz'))
    @lru_cache(None)
    def raising(lam):
        ir=frame(lam);ref=min(rows[lam],key=lambda x:(x['Level'],x['Index']))
        return ir.raising(cached_components(lam)[ref['Index']])
    irrn=frame(nu)
    report('preparing-generator-components',XTasks=len(xs))
    compsn=[irrn.components(p) if p else None for p in parts]
    rn=irrn.raising(next(c for c in compsn if c))
    totals={'XTasks':len(xs),'CompletedXTasks':0,'NullMultiplets':0,'FormalWardRows':0,'PublicL8CompatibleRows':0}
    for xi,x in enumerate(xs):
        key=NAME+'-'+x['Key'];done=STAGE/'completed'/(key+'.json')
        if done.exists():
            old=json.loads(done.read_text())
            for f in ('NullMultiplets','FormalWardRows','PublicL8CompatibleRows'):totals[f]+=old[f]
            totals['CompletedXTasks']+=1;continue
        started=time.monotonic();lamx=x['Lam'];irrx=frame(lamx)
        report('preparing-X-components',X=key,XIndex=xi,XTasks=len(xs))
        compsx=cached_components(lamx)[x['Index']];rx=raising(lamx)
        possible={tuple(a+b for a,b in zip(wa,wb)) for wa in irrx.weights for wb in irrn.weights}
        records=[]
        for lam,rr in rows.items():
            if lam not in possible:continue
            eligible=[r for r in rr if r['Level']+x['Level']+SHIFTS[NAME]<=18]
            if not eligible:continue
            ckey=NAME+'-'+frames[lamx]+'-to-'+frames[lam]
            cp=STAGE/'cache'/(ckey+'.pkl.gz')
            if cp.exists():couplings=read(cp)
            else:
                report('computing-highest-weight-couplings',X=key,TargetFrame=frames[lam])
                couplings=Pa.tensor_highest(irrx,rx,irrn,rn,lam);dump(cp,couplings)
            for ci,a in enumerate(couplings):
                nkey=key+'-to-'+frames[lam]+'-cg%d'%ci
                npth=STAGE/'nulls'/(nkey+'.pkl.gz');meta=STAGE/'nulls'/(nkey+'.json')
                if npth.exists() and meta.exists():rec=json.loads(meta.read_text())
                else:
                    report('forming-ordered-null-multiplet',X=key,TargetFrame=frames[lam],Coupling=ci)
                    null=tuple(Pa._lin((z,Pa.star(compsx[k],cn[d])) for (k,d),z in a.items()) if cn else {} for cn in compsn)
                    if not any(null):continue
                    report('checking-null-highest-weight',X=key,TargetFrame=frames[lam],Terms=[len(p) for p in null])
                    for p in null:
                        assert all(B.weight_of(m)==lam for m in p),nkey
                        assert all(not B.derive(p,E) for E in B.action()['raise']),nkey
                    admitted_l8=(x['Level']+ln<=8 or (lamx==SINGLET and x['Grade'][1:]==(0,0)))
                    target_rows=[{'Index':r['Index'],'RowKey':r['Key'],
                                  'PublicL8TruncationCompatible':bool(admitted_l8 and r['Level']+x['Level']+SHIFTS[NAME]<=16),
                                  'DomainAdmitted':False} for r in eligible]
                    rec={'Key':nkey,'Family':NAME,'XKey':x['Key'],'TargetFrame':frames[lam],'Weight':lam,
                         'PartsTerms':[len(p) for p in null],'WardRows':target_rows,
                         'HighestWeightCheckedExactly':True,'OrderedProduct':'X star N',
                         'FormalCandidatesOnly':True,'DomainAdmissionPending':True,'SDPReady':False}
                    dump(npth,{'Lam':lam,'Parts':null,'Metadata':rec})
                    rec['FileSHA256']=hashlib.sha256(npth.read_bytes()).hexdigest();save(meta,rec)
                records.append(rec)
        stat={'Family':NAME,'XKey':x['Key'],'NullMultiplets':len(records),
              'FormalWardRows':sum(len(r['WardRows']) for r in records),
              'PublicL8CompatibleRows':sum(w['PublicL8TruncationCompatible'] for r in records for w in r['WardRows']),
              'NullKeys':[r['Key'] for r in records],'Seconds':time.monotonic()-started,
              'FormalCandidatesOnly':True,'DomainAdmissionPending':True,'SDPReady':False}
        save(done,stat)
        for f in ('NullMultiplets','FormalWardRows','PublicL8CompatibleRows'):totals[f]+=stat[f]
        totals['CompletedXTasks']+=1;report('X-task-complete',**totals)
    save(STAGE/(NAME+'-summary.json'),dict(totals,FormalCandidatesOnly=True,DomainAdmissionPending=True,SDPReady=False))
    report('formal-Ward-inputs-generated',**totals,DomainAdmissionPending=True,SDPReady=False)

if __name__=='__main__':
    try:main()
    except Exception:
        error=traceback.format_exc();save(STAGE/'failures'/(NAME+'.json'),{'JobID':JOB,'Error':error})
        report('failed',Error=error);raise
