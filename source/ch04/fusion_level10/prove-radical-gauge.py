"""Prove a sufficient diagonal rationalizing gauge from exact surd encodings.

Track square classes modulo Q(i,sqrt(2)) through EVERY nonzero local CG and
recursive coefficient. If any sum mixes different classes, the proof fails;
sampled values are never used to declare an exact algebraic identity.
"""
import datetime,hashlib,json,time,traceback
from pathlib import Path
R=Path(__file__).resolve().parent

def save(name,data):
    p=R/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data,indent=2));t.replace(p)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def report(stage,**kw):save('radical-gauge-progress.json',dict(Stage=stage,Time=datetime.datetime.now().isoformat(),**kw))
def signature(coeff):
    signatures=set()
    for part in ['Real','Imaginary']:
        rec=coeff[part]
        if int(rec['Numerator'])==0:continue
        b=0
        for p in rec['SquareClassPrimes']:
            if p!=2:b^=1<<p
        signatures.add(b)
    assert len(signatures)==1,('nonzero coefficient is not homogeneous modulo Q(i,sqrt(2))',coeff)
    return next(iter(signatures))
def packet(kind,key):
    p=R/('encoded-vertices' if kind=='vertex' else 'encoded-sectors')/(key+'.json')
    rec=json.loads((R/'encoding-completed'/(kind+'-'+key+'.json')).read_text());assert rec['Passed'] and sha(p)==rec['OutputSHA256']
    d=json.loads(p.read_text());assert d['ExactEncodingReplay'];return d,[signature(c) for c in d['Catalog']]
def repkey(group,weight):return group,tuple(weight)
def primes(bits):return [p for p in range(bits.bit_length()) if (bits>>p)&1]
def radicand(bits):
    n=1
    for p in primes(bits):n*=p
    return str(n)

def main():
    started=time.monotonic();cfg=json.loads((R/'prove-radical-gauge-config.json').read_text())
    for n,h in cfg['Sources'].items():assert sha(R/n)==h,('source hash',n)
    assert json.loads((R/'fusion-modular-audit-result.json').read_text())['Passed']
    receipt=json.loads((R/'primitive-operator-gauge-export-result.json').read_text());assert receipt['Passed'] and sha(R/'encoded-primitive-operator-gauge.json')==receipt['OutputSHA256']
    primitive=json.loads((R/'encoded-primitive-operator-gauge.json').read_text());cat=[signature(c) for c in primitive['Catalog']]
    profiles={repkey('color',[0,0]):[0],repkey('spin',[0,0,0,0]):[0]};vertex_classes={};rows={};cgchecks=0;recursivechecks=0;metricchecks=0
    try:
        for rec in primitive['PrimitiveRepresentations']:
            a=primitive['Arrays'][rec['Name']];labels=[None]*a['Shape'][0]
            for (i,j),ci in a['Entries']:
                b=cat[ci-1];assert labels[i-1] in (None,b),('primitive operator component mixes square classes',rec['Name'],i)
                labels[i-1]=b
            assert all(b is not None for b in labels);profiles[repkey(rec['Group'],rec['Irrep'])]=labels
        plan=json.loads((R/'fusion-plan.json').read_text());pending=list(plan['Vertices'])
        while pending:
            progressed=False
            for v in list(pending):
                ka=repkey(v['Group'],v['A']);kb=repkey(v['Group'],v['B']);kc=repkey(v['Group'],v['C'])
                if ka not in profiles or kb not in profiles:continue
                d,cat=packet('vertex',v['ID']);assert len(profiles[ka])==d['Dimensions'][1] and len(profiles[kb])==d['Dimensions'][2]
                for mu,a in d['Arrays'].items():
                    labels=[None]*a['Shape'][0]
                    for (i,j,k),ci in a['Entries']:
                        b=cat[ci-1]^profiles[ka][j-1]^profiles[kb][k-1];cgchecks+=1
                        assert labels[i-1] in (None,b),('local CG component mixes square classes',v['ID'],mu,i)
                        labels[i-1]=b
                    assert all(b is not None for b in labels)
                    if kc not in profiles:profiles[kc]=[b^labels[0] for b in labels]
                    chi=labels[0]^profiles[kc][0]
                    assert all(b==chi^c for b,c in zip(labels,profiles[kc])),('inconsistent representation component gauge',v['ID'],mu)
                    vertex_classes[(v['ID'],int(mu))]=chi
                pending.remove(v);progressed=True
                report('exact-local-CG-signature-proof',Vertices=len(plan['Vertices'])-len(pending),CoefficientChecks=cgchecks)
            assert progressed,('unresolved representation dependencies',[v['ID'] for v in pending])
        manifest=json.loads((R/'projection-manifest.json').read_text())
        for task in sorted(manifest['Sectors'],key=lambda t:(sum(t['Grade']),t['ID'])):
            d,cat=packet('sector',task['ID']);labels=[None]*d['PBWRows']
            if d['BaseField'] is not None:labels=[0]*d['PBWRows']
            else:
                for rec in d['Records']:
                    previous=rows[rec['PrefixSectorID']];chi=vertex_classes[(rec['ColorVertexID'],rec['ColorMultiplicity'])]^vertex_classes[(rec['SpinVertexID'],rec['SpinMultiplicity'])]
                    a=d['Arrays'][rec['CoefficientArray']]
                    for (i,j),ci in a['Entries']:
                        b=cat[ci-1]^previous[j-1]^chi;recursivechecks+=1
                        assert labels[i-1] in (None,b),('PBW row mixes square classes',task['ID'],i,primes(labels[i-1]) if labels[i-1] is not None else None,primes(b))
                        labels[i-1]=b
            assert all(b is not None for b in labels)
            for (i,j),ci in d['Arrays']['BasisMetric']['Entries']:
                assert cat[ci-1]==labels[i-1]^labels[j-1],('basis metric gauge mismatch',task['ID'],i,j);metricchecks+=1
            rows[task['ID']]=labels;report('exact-recursive-row-signature-proof',Sectors=len(rows),Rows=sum(map(len,rows.values())),CoefficientChecks=recursivechecks)
        assert len(rows)==974 and sum(map(len,rows.values()))==4962
        payload=dict(Schema='SU3-L10-exact-positive-diagonal-gauge-v1',BaseField='Q(i,sqrt(2))',
            Convention='new_row[r] = old_row[r] / sqrt(PositiveRadicand[r]); inverse scales are retained',
            Sectors={key:[dict(PrimeFactors=primes(b),PositiveRadicand=radicand(b)) for b in bs] for key,bs in rows.items()},
            RepresentationComponentProfiles=[dict(Group=k[0],Irrep=k[1],SquareClasses=[primes(b) for b in v]) for k,v in profiles.items()],
            LocalVertexProfiles=[dict(ID=k[0],Multiplicity=k[1],SquareClass=primes(v)) for k,v in vertex_classes.items()])
        save('exact-radical-gauge.json',payload)
        save('radical-gauge-result.json',dict(Passed=True,ExactAlgebraicSignatureProof=True,Vertices=162,Sectors=974,RowsIncludingVacuum=4963,
            LocalCoefficientChecks=cgchecks,RecursiveCoefficientChecks=recursivechecks,MetricCoefficientChecks=metricchecks,BaseField='Q(i,sqrt(2))',
            PositiveInvertibleDiagonalCongruence=True,CoordinatesRemoved=0,FullGramCoefficientsGenerated=False,SDPStarted=False,Seconds=time.monotonic()-started,
            OutputSHA256=sha(R/'exact-radical-gauge.json')))
    except Exception:
        save('radical-gauge-result.json',dict(Passed=False,Error=traceback.format_exc(),VerticesCompleted=len(vertex_classes),SectorsCompleted=len(rows),NoProductionBasisChanged=True));raise

if __name__=='__main__':main()
