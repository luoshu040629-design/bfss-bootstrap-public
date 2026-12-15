"""Extend the verified Gram reuse to all cached scalar/spinor Stage-A pairs.

This is the color-singlet scalar/spinor subset, not full source coverage.
Each pair replays its actions exactly; one combined finite-chart rank pass
then reuses the established P4 equations and all successful pair rows.
"""
import hashlib,json,multiprocessing,os,sys,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic()


def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,data):
    t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data,separators=(',',':')));t.replace(p)


def pairs(manifest):
    from ward_scope import weight
    left=[s for s in manifest['Sectors'] if s['Color']==[0,0] and s['Spin']==[0,0,0,0]
          and s['Grade'][2]%2==0 and weight(s['Grade'])<=9]
    right=[s for s in manifest['Sectors'] if s['Color']==[0,0] and s['Spin']==[0,0,0,1]
           and s['Grade'][2]%2==1 and weight(s['Grade'])<=9]
    return [dict(Left=l['Grade'],Right=r['Grade'],SourceRows=l['ExpectedRows']*r['ExpectedRows'],
                 Label='-'.join(map(str,l['Grade']))+'__'+'-'.join(map(str,r['Grade'])))
            for l in left for r in right if weight(l['Grade'])+weight(r['Grade']) in (15,17)]


def run_pair(task):
    import high_ward_gram_reuse_pilot as worker
    out=S/task['Label'];out.mkdir(exist_ok=True)
    worker.S=out;worker.START=time.monotonic()
    try:
        worker.main(task['Left'],task['Right'],rank_result=False)
        result=read(out/'result.json');assert result['Passed']
        raw=read(out/'raw-real-ward-rows.json');assert raw['Passed']
        return dict(Label=task['Label'],Passed=True,RawRowsSHA256=sha(out/'raw-real-ward-rows.json'),
            RealRows=len(raw['Rows']),Seconds=result['Seconds'])
    except Exception:
        save(out/'error.json',dict(Error=traceback.format_exc()))
        raise


def main():
    from high_ward_project_p4 import certify_increment
    tasks=pairs(read(R/'projection-manifest.json'));assert len(tasks)==18
    save(S/'pair-plan.json',dict(Passed=True,Pairs=tasks,SpanningSources=sum(t['SourceRows'] for t in tasks),
        ColorSingletScalarSpinorSubsetOnly=True,FullSourceCoverage=False))
    prior=H/'gram-reuse-pilot-v3-complete';reference=read(prior/'result.json')
    assert reference['Passed'] and reference['CombinedRank']==1341
    assert reference['RankSummary']['CurrentHiddenGaugeDirectionsAnnihilated']
    # Reuse the complete independently checked default pair, including its
    # packet provenance. No scientific input or previous result is rewritten.
    raw=read(prior/'raw-real-ward-rows.json');assert raw['Passed']
    packet_index=read(R/'full-generation-20261130/contact-repair-v2/original-Gram-packets/index.json')
    for proof in raw['PacketProofs']:
        artifact=next(a for a in packet_index['Artifacts'] if a['BlockIndex']==proof['Block'])
        assert proof['SHA256']==artifact['SHA256'] and sha(Path(proof['Path']))==proof['SHA256']
    completed={};rows=list(raw['Rows'])
    for task in list(tasks):
        if task['Left']==[4,0,0] and task['Right']==[3,0,1]:
            completed[task['Label']]=dict(Passed=True,Reused=True,RawRowsSHA256=sha(prior/'raw-real-ward-rows.json'))
            tasks.remove(task)
    assert len(tasks)==17
    available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))//1024**2
    workers=min(8,int(os.environ.get('SLURM_CPUS_PER_TASK','1')),max(0,(available-16)//12),len(tasks))
    assert workers>=1
    with multiprocessing.get_context('fork').Pool(workers) as pool:
        for result in pool.imap_unordered(run_pair,tasks,chunksize=1):
            completed[result['Label']]=result
            data=read(S/result['Label']/'raw-real-ward-rows.json');rows.extend(data['Rows'])
            save(S/'progress.json',dict(Stage='cached-scalar-spinor-Gram-pairs',Completed=len(completed),
                Total=18,Workers=workers,RealRows=len(rows),Seconds=time.monotonic()-START))
    save(S/'raw-real-ward-rows.json',dict(Passed=True,Rows=rows,Pairs=completed,
        AllLowRowActionPolynomialsReplayed=True,AllQuantumContactsIncluded=True,
        ColorSingletScalarSpinorSubsetOnly=True,FullSourceCoverage=False))
    old=read(H/'p4-batch-v3-complete/raw-real-ward-rows.json');assert old['Passed']
    save(S/'progress.json',dict(Stage='one-combined-incremental-rank-pass',RealRows=len(rows),Seconds=time.monotonic()-START))
    rank=certify_increment(old['Rows']+rows);save(S/'combined-rank-proof.json',rank)
    summary={k:v for k,v in rank.items() if k not in ['RestrictedNewRows','ExactNewRowCombinationWitnesses']}
    save(S/'result.json',dict(Passed=True,Pairs=18,SpanningSources=75,CompletedPairs=completed,
        ReusedReferencePairs=1,Workers=workers,CombinedRank=rank['AugmentedFiniteOuterExactRank'],
        NewIndependentRowsBeyondReference=rank['AugmentedFiniteOuterExactRank']-1341,RankSummary=summary,
        NoGlobalCoefficientMinorBuilt=True,ColorSingletScalarSpinorSubsetOnly=True,
        PhysicalDomainCertifiedUnconditionally=False,FullHighWardExtensionComplete=False,
        NewSDPStarted=False,Seconds=time.monotonic()-START))


if __name__=='__main__':main()
