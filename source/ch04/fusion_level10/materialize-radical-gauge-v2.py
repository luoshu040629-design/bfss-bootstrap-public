"""Materialize a proven invertible gauge over Q(i,sqrt(2)).

Only recursive coordinates are emitted. The original raw-path Basis stays
in the immutable source archive. Every scalar is checked by an independent
exact squared-ratio identity and by its real sign; no numerical tolerance.
The representation component metric is retained, not replaced by identity.
"""
import datetime,hashlib,json,math,time,traceback
from collections import Counter
from fractions import Fraction
from pathlib import Path
R=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,x):
    p=R/name;p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(x,separators=(',',':')));t.replace(p)
def product(ps):return math.prod(ps)
def key(g,w):return g,tuple(w)
def primitive_part(q,ps):return dict(Numerator=str(q.numerator),Denominator=str(q.denominator),SquareClassPrimes=ps)
def convert_part(old,positive,negative):
    q=Fraction(int(old['Numerator']),int(old['Denominator']))
    if not q:return primitive_part(q,[])
    counts=Counter(old['SquareClassPrimes'])
    for ps in positive:counts.update(ps)
    for ps in negative:counts.subtract(ps)
    z=q;remain=[]
    for p,n in sorted(counts.items()):
        power=n//2;z*=Fraction(p)**power
        if n%2:remain.append(p)
    assert set(remain)<=set([2]),('gauge did not rationalize',remain)
    # Independent equality: sign + squared value uniquely determine a real
    # algebraic number because all rescaling roots are positive.
    lhs=q*q*product(old['SquareClassPrimes'])
    for ps in positive:lhs*=product(ps)
    for ps in negative:lhs/=Fraction(product(ps))
    assert z*z*product(remain)==lhs and (z>0)==(q>0)
    return primitive_part(z,remain)
def convert(old,positive,negative):return {part:convert_part(old[part],positive,negative) for part in ('Real','Imaginary')}

def main():
    started=time.monotonic();cfg=json.loads((R/'materialize-radical-gauge-v2-config.json').read_text())
    for n,h in cfg['Sources'].items():assert sha(R/n)==h,('source hash',n)
    receipt=json.loads((R/'radical-gauge-result.json').read_text());assert receipt['Passed'] and sha(R/'exact-radical-gauge.json')==receipt['OutputSHA256']
    gauge=json.loads((R/'exact-radical-gauge.json').read_text())
    prof={key(x['Group'],x['Irrep']):x['SquareClasses'] for x in gauge['RepresentationComponentProfiles']}
    chi={(x['ID'],x['Multiplicity']):x['SquareClass'] for x in gauge['LocalVertexProfiles']}
    row={s:[r['PrimeFactors'] for r in rs] for s,rs in gauge['Sectors'].items()}
    plan=json.loads((R/'fusion-plan.json').read_text());manifest=json.loads((R/'projection-manifest.json').read_text())
    done=[];count=0
    def source(kind,ident):
        p=R/('encoded-vertices' if kind=='vertex' else 'encoded-sectors')/(ident+'.json')
        rec=json.loads((R/'encoding-completed'/(kind+'-'+ident+'.json')).read_text());assert rec['Passed'] and sha(p)==rec['OutputSHA256']
        return json.loads(p.read_text()),rec['OutputSHA256']
    def emit(d,tag,original_hash,scales,metadata):
        nonlocal count
        catalog=[];ids={};arrays={}
        for name,scale in scales.items():
            a=d['Arrays'][name];entries=[]
            for idx,ci in a['Entries']:
                positive,negative=scale(idx)
                c=convert(d['Catalog'][ci-1],positive,negative);ck=json.dumps(c,sort_keys=True)
                if ck not in ids:ids[ck]=len(catalog)+1;catalog.append(c)
                entries.append([idx,ids[ck]]);count+=1
            arrays[name]=dict(Shape=a['Shape'],Entries=entries)
        out={k:v for k,v in d.items() if k not in ('Catalog','Arrays','Schema','Hash','HashConvention')}
        out.update(Schema='SU3-L10-rationalized-recursive-encoding-v1',Catalog=catalog,Arrays=arrays,SourceEncodedSHA256=original_hash,
            GaugeSHA256=receipt['OutputSHA256'],ExactPositiveSquareRootReplay=True,CoefficientField='Q(i,sqrt(2))',**metadata)
        name='rationalized-v2-'+tag+'.json';save(name,out)
        done.append(dict(Path=name,OutputSHA256=sha(R/name),SourceSHA256=original_hash,Entries=sum(len(x['Entries']) for x in arrays.values())))
        save('rational-gauge-v2-progress.json',dict(Stage='materializing-exact-gauge',Time=datetime.datetime.now().isoformat(),Artifacts=len(done),CoefficientChecks=count))
    try:
        for v in plan['Vertices']:
            d,h=source('vertex',v['ID']);ha=prof[key(v['Group'],v['A'])];hb=prof[key(v['Group'],v['B'])];hc=prof[key(v['Group'],v['C'])]
            scales={mu:(lambda idx,mu=int(mu):([ha[idx[1]-1],hb[idx[2]-1]],[hc[idx[0]-1],chi[(v['ID'],mu)]])) for mu in d['Arrays']}
            emit(d,'vertices/'+v['ID'],h,scales,dict(InputComponentGauges=[ha,hb],OutputComponentGauge=hc,
                LocalMultiplicityGauges={mu:chi[(v['ID'],int(mu))] for mu in d['Arrays']},OrthonormalInEuclideanMetric=False))
        for t in manifest['Sectors']:
            d,h=source('sector',t['ID']);rr=row[t['ID']]
            scales={'BasisMetric':lambda idx: ([],[rr[idx[0]-1],rr[idx[1]-1]])}
            for rec in d['Records']:
                previous=row[rec['PrefixSectorID']];cc=chi[(rec['ColorVertexID'],rec['ColorMultiplicity'])];ss=chi[(rec['SpinVertexID'],rec['SpinMultiplicity'])]
                scales[rec['CoefficientArray']]=lambda idx,previous=previous,cc=cc,ss=ss:([previous[idx[1]-1],cc,ss],[rr[idx[0]-1]])
            emit(d,'sectors/'+t['ID'],h,scales,dict(RowPositiveRadicands=[product(ps) for ps in rr],
                OutputComponentMetricFactors=dict(Color=[product(ps) for ps in prof[key('color',d['Color'])]],Spin=[product(ps) for ps in prof[key('spin',d['Spin'])]]),
                RawPathBasisRetainedInSource=True,RowConvention='new_row = original_row/sqrt(row_radicand)',
                RecursiveEvaluationConvention='evaluated component = new_row/sqrt(color_metric_factor*spin_metric_factor)'))
        p=R/'encoded-primitive-operator-gauge.json';pr=json.loads((R/'primitive-operator-gauge-export-result.json').read_text());assert pr['Passed'] and sha(p)==pr['OutputSHA256']
        d=json.loads(p.read_text());scales={}
        for rec in d['PrimitiveRepresentations']:
            hp=prof[key(rec['Group'],rec['Irrep'])]
            scales[rec['Name']]=lambda idx,hp=hp:([],[hp[idx[0]-1]])
        emit(d,'primitive-operators',sha(p),scales,dict(OriginalCoordinateInverseRetained=True))
        assert len(done)==1137
        save('rational-gauge-v2-index.json',dict(Passed=True,Artifacts=done,GaugeSHA256=receipt['OutputSHA256']))
        save('rational-gauge-v2-result.json',dict(Passed=True,Artifacts=len(done),Vertices=162,Sectors=974,RowsIncludingVacuum=4963,
            ExactScalarChecks=count,BaseField='Q(i,sqrt(2))',CoordinatesRemoved=0,OutputComponentMetricRetained=True,
            IndexSHA256=sha(R/'rational-gauge-v2-index.json'),Seconds=time.monotonic()-started,FullGramPencil=False,SDPStarted=False))
    except Exception:
        save('rational-gauge-v2-result.json',dict(Passed=False,ArtifactsCompleted=len(done),Error=traceback.format_exc(),OriginalArtifactsUnchanged=True));raise

if __name__=='__main__':main()
