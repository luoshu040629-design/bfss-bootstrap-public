"""Remote algebraic replay, separate from physical domain assumptions."""
import gzip,hashlib,json
from fractions import Fraction as F
from pathlib import Path
W=Path(__file__).resolve().parent
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
maps=read(W/'exact-tail-kernel-maps.json')
index=read(R/'rational-gauge-v2-index.json');gate=read(R/'rational-gauge-v2-result.json')
assert gate['Passed'] and sha(R/'rational-gauge-v2-index.json')==gate['IndexSHA256']
entries={d['Path']:d for d in index['Artifacts']}
checked=0
for name,digest in maps['SourceSHA256'].items():
    assert sha(R/name)==digest,('closure unchanged',name)
    if name in entries:
        assert entries[name]['OutputSHA256']==digest,('exact rational gauge index',name);checked+=1
assert checked>=164
gp=read(R/'gram-contraction-plan.json');nm=read(R/'ward-nullspace-complete-maps.json')
assert sha(R/'ward-nullspace-complete-maps.json')==read(R/'ward-nullspace-complete-result.json')['OutputSHA256']
bysector={m['SectorID']:m for m in maps['Maps']}
nullblocks={b['Block']:b for b in nm['Blocks']}
affected=[];zeros=[];totalnull=0;blocks=[]
for b in gp['Blocks']:
    lookup={i:bysector[r['SectorID']] for i,r in enumerate(b['Rows']) if r['SectorID'] in bysector}
    pivots=[i for i,m in lookup.items() if b['Rows'][i]['SectorRow']==m['PivotRowOneBased']-1]
    assert len(pivots) in (0,1)
    # RREFRows span the original common-null operators.  The tail vector is
    # real Q(sqrt2), so conjugating the null coefficients preserves zero.
    values=[]
    for i,r in enumerate(b['Rows']):
        values.append([F(x) for x in lookup[i]['TailFunctional'][r['SectorRow']]] if i in lookup else [F(0),F(0)])
    accumulated={}
    for pivot,j,co in nullblocks[b['ID']]['RREFEntries']:
        a=[F(x) for x in co];v=values[j]
        product=[a[0]*v[0]+2*a[1]*v[1],a[0]*v[1]+a[1]*v[0],
                 a[2]*v[0]+2*a[3]*v[1],a[2]*v[1]+a[3]*v[0]]
        old=accumulated.setdefault(pivot,[F(0)]*4)
        for k in range(4):old[k]+=product[k]
    assert all(not any(a) for a in accumulated.values()),('Ward null tail admission',b['ID'])
    rank=nullblocks[b['ID']]['ConditionalNullRank'];totalnull+=rank
    order=b['Order']-len(pivots)
    rec=dict(Block=b['ID'],OriginalOrder=b['Order'],FiniteNormOrder=order,KnownWardNullity=rank,
             OrderAfterKnownNulls=order-rank,RemovedOldRowsZeroBased=pivots)
    if pivots:affected.append(rec)
    if not order:zeros.append(b['ID'])
    blocks.append(rec)
assert totalnull==116 and len(affected)==18
result=dict(Passed=True,InputSourceFilesChecked=checked,AllSourceHashesUnchanged=True,
            ExactGaugeIndexSHA256=gate['IndexSHA256'],TailKernelMapsSHA256=sha(W/'exact-tail-kernel-maps.json'),
            GramPlanSHA256=sha(R/'gram-contraction-plan.json'),ProjectionManifestSHA256=sha(R/'projection-manifest.json'),
            KnownWardNullMapSHA256=sha(R/'ward-nullspace-complete-maps.json'),
            OriginalRows=sum(b['OriginalOrder'] for b in blocks),FiniteNormRows=sum(b['FiniteNormOrder'] for b in blocks),
            FiveXRowsBefore=718,FiveXRowsAfter=700,RemovedDirections=18,
            OriginalBlocks=len(blocks),NonemptyFiniteNormBlocks=sum(b['FiniteNormOrder']>0 for b in blocks),
            RemovedBlocks=zeros,KnownWardNullity=totalnull,AllKnownWardNullsInsideFiniteNormSpace=True,
            RowsAfterKnownWardNulls=sum(b['OrderAfterKnownNulls'] for b in blocks),
            MaxFiniteNormOrder=max(b['FiniteNormOrder'] for b in blocks),MaxOrderAfterKnownNulls=max(b['OrderAfterKnownNulls'] for b in blocks),
            OriginalOrderedEntries=sum(b['OriginalOrder']**2 for b in blocks),
            FiniteNormOrderedEntries=sum(b['FiniteNormOrder']**2 for b in blocks),
            OrderedEntriesAfterKnownNulls=sum(b['OrderAfterKnownNulls']**2 for b in blocks),
            AffectedBlocks=affected,PhysicalDomainCertified=False,RebuiltWardRankCertified=False,
            RebuiltMomentVariableCountCertified=False,NewMaximalCommonKernelCertified=False,
            ProductionModelModified=False,SDPSolverLaunched=False)
(W/'tail-kernel-validation.json').write_text(json.dumps(result,indent=2))
compact=dict(Validation=result,Maps=[{k:v for k,v in m.items() if k!='RetainedRowMap'} for m in maps['Maps']],
             ExactOrbitTrials=maps['ExactOrbitTrials'],SourceSHA256=maps['SourceSHA256'])
raw=json.dumps(compact,separators=(',',':')).encode()
(W/'tail-kernel-review-compact.json').write_bytes(raw)
print(json.dumps(result))
