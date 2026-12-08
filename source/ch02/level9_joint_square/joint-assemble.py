"""Exact lift of the re-exported native9 polynomial source; no frozen model."""
import collections,hashlib,importlib.util,json,time
from fractions import Fraction as Q
from pathlib import Path
ROOT=Path(__file__).resolve().parent;REF=ROOT.parent/'largeN-native9-x0p356-20261126-v1';OUT=ROOT/'lifted'
spec=importlib.util.spec_from_file_location('engine',ROOT/'modular-exact.py');E=importlib.util.module_from_spec(spec);spec.loader.exec_module(E)
CAP=Q(89,250)
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,d):Path(p).write_text(json.dumps(d,indent=2))
def line(f,d):f.write(json.dumps(d,separators=(',',':'))+'\n')
def rows(p):
    with Path(p).open() as f:
        for l in f:yield json.loads(l)
def field(d):
    r={j:E.decode(a) for j,a in zip(d['Indices'],d['Coefficients']) if a}
    if d['Constant']:r[0]=E.decode(d['Constant'])
    return r
def addrow(a,b,scale=Q(1)):
    c=dict(a)
    for j,v in b.items():
        w=E.add(c.get(j,{}),{d:q*scale for d,q in v.items()})
        if w:c[j]=w
        else:c.pop(j,None)
    return c
def enc(r):
    keys=sorted(j for j in r if j)
    return dict(Indices=keys,Coefficients=[E.encode(r[j]) for j in keys],Constant=E.encode(r.get(0,{})))
def key(r):return hashlib.sha256(json.dumps(enc(r),separators=(',',':')).encode()).hexdigest()
def fixed(d,x=CAP):
    r={}
    for degree,a in d['Powers']:r=addrow(r,field(a),x**degree)
    return r
def main():
    began=time.time();OUT.mkdir(exist_ok=True);reports=[];coords=set();affected=set();generators=set();polys=[]
    for k in range(157):
        stem=ROOT/'poly'/('part-{:03d}'.format(k));rep=read(str(stem)+'-result.json');assert rep['Passed'] and rep['Rank']==k
        assert sha(str(stem)+'-equations.jsonl')==rep['EquationsSHA256'];reports.append(rep);affected.update(rep['AffectedOriginalCoordinates']);polys.append(Path(str(stem)+'-equations.jsonl'))
        if rep['ConeDimension']:
            assert sha(str(stem)+'-cone.jsonl')==rep['ConeSHA256'];polys.append(Path(str(stem)+'-cone.jsonl'))
    objective=read(ROOT/'poly/objective.json')
    def collect(d):
        for degree,a in d['Powers']:
            coords.update(a['Indices'])
            for terms in a['Coefficients']+[a['Constant']]:
                for rad,unused,unused2 in terms:generators.update(E.factor(rad))
    for p in polys:
        for d in rows(p):
            if 'Powers' in d:collect(d)
    collect(objective);original=sorted(coords);index={j:i+1 for i,j in enumerate(original)};x=len(index)+1;s=x+1;products={j:s+1+i for i,j in enumerate(sorted(affected))};n=s+len(products)
    assert affected<=coords and n<123083
    def lift(d):
        r={}
        for degree,a in d['Powers']:
            assert degree<=2 and (degree<=1 or not a['Indices'])
            for j,v in field(a).items():
                t=(0 if degree==0 else x if degree==1 else s) if j==0 else index[j] if degree==0 else products[j]
                r=addrow(r,{t:v})
        return r
    def multiply_x(r):
        inverse={index[j]:products[j] for j in affected};inverse.update({0:x,x:s});assert set(r)<=set(inverse)
        return {inverse[j]:v for j,v in r.items()}
    # Exact specialization, including multiplicities, against the accepted .356 model.
    expected=collections.Counter()
    for component in range(2):
        p=REF/'reduction/native9-projection-preflight'/('component-{}-native9.jsonl'.format(component))
        for d in rows(p):expected[key(field(d))]+=1
    actual=collections.Counter();equations=0;product_eq=0;active=set();product_seen=set();extra=OUT/'product-equations.jsonl'
    with (OUT/'equations.jsonl').open('w') as target,extra.open('w') as product:
        for k in range(157):
            for d in rows(ROOT/'poly'/('part-{:03d}-equations.jsonl'.format(k))):
                v=fixed(d)
                if v:actual[key(v)]+=1
                r=lift(d);active.update(j for j in r if j);line(target,{**{k:v for k,v in d.items() if k!='Powers'},**enc(r)});equations+=1
                if all(degree==0 for degree,a in d['Powers']) and set(r)-{0}<=set(index[j] for j in affected):
                    lifted=multiply_x(r);h=key(lifted)
                    if lifted and h not in product_seen:
                        product_seen.add(h);line(product,dict(Kind='x-times-parameter-free-equality',**enc(lifted)));product_eq+=1;active.update(j for j in lifted if j)
        product.flush();target.write(extra.read_text())
    comparison=dict(Passed=actual==expected,ExpectedRows=sum(expected.values()),ActualRows=sum(actual.values()),MissingCount=sum((expected-actual).values()),ExtraCount=sum((actual-expected).values()),X2=[89,250],AllCoefficientsComparedExactly=True)
    dump(OUT/'fixed-specialization-comparison.json',comparison);assert comparison['Passed'],comparison
    # Matrix entries use compact coordinates, with exact lift provenance.
    cones=[];localizers=[];localizer_seen=set();gram_checks=[]
    def save_cone(name,header,entries):
        path=OUT/(name+'.jsonl')
        with path.open('w') as f:
            line(f,header)
            for (i,j),r in sorted(entries.items()):
                if r:line(f,dict(I=i,J=j,**enc(r)))
        cones.append(dict(Path=str(path),SHA256=sha(path),**header))
    permitted=set(index[j] for j in affected)|{0,x}
    for k in range(128,156):
        rep=reports[k]
        if not rep['ConeDimension']:continue
        seq=rows(ROOT/'poly'/('part-{:03d}-cone.jsonl'.format(k)));header=next(seq);docs=list(seq);entries={(d['I'],d['J']):lift(d) for d in docs};block=header['OriginalBlock'];dim=header['Dimension'];keep=header['KeptOriginalComplexIndices']
        reference=rows(REF/'reduction/exact'/('block-{:02d}-cone.jsonl'.format(block)));rh=next(reference);orig_n=rh['Dimension']//2;indices=keep+[j+orig_n for j in keep];inverse={v:i+1 for i,v in enumerate(indices)};original_entries={}
        for d in reference:
            if d['I'] in inverse and d['J'] in inverse:original_entries[inverse[d['I']],inverse[d['J']]]=field(d)
        specialized={(d['I'],d['J']):fixed(d) for d in docs if fixed(d)};original_entries={ij:r for ij,r in original_entries.items() if r}
        assert specialized==original_entries,('Gram specialization differs',block)
        gram_checks.append(dict(Block=block,Entries=len(specialized),Passed=True))
        save_cone('gram-{:02d}'.format(block),dict(Kind='native9-Gram',OriginalBlock=block,Dimension=dim,KeptOriginalComplexIndices=keep),entries)
        # Positive 2x2 principal matrices H imply xH and (cap-x)H are PSD.
        for i in range(1,dim+1):
            for j in range(i+1,dim+1):
                selected={(1,1):entries.get((i,i),{}),(1,2):entries.get((i,j),{}),(2,2):entries.get((j,j),{})};support=set().union(*(set(r) for r in selected.values()))
                if x not in support or not (support & (permitted-{0,x})) or not support<=permitted:continue
                if not selected[1,1] or not selected[2,2]:continue
                fingerprint=tuple((ij,key(r)) for ij,r in selected.items())
                if fingerprint in localizer_seen:continue
                localizer_seen.add(fingerprint);xh={ij:multiply_x(r) for ij,r in selected.items()};cap_h_minus_xh={ij:addrow({c:{d:q*CAP for d,q in a.items()} for c,a in r.items()},xh[ij],Q(-1)) for ij,r in selected.items()};number=len(localizers)+1
                provenance=dict(SourceBlock=block,PrincipalIndices=[i,j],Dimension=2,Kind='product-localizer')
                save_cone('localizer-{:03d}-x'.format(number),dict(**provenance,Multiplier='x'),xh)
                save_cone('localizer-{:03d}-cap-minus-x'.format(number),dict(**provenance,Multiplier='cap-x'),cap_h_minus_xh)
                localizers.append(provenance)
    one={1:Q(1)}
    save_cone('interval-lower',dict(Kind='interval-bound',Dimension=1),{(1,1):{x:one}})
    save_cone('interval-upper',dict(Kind='interval-bound',Dimension=1),{(1,1):{0:{1:CAP},x:{1:Q(-1)}}})
    save_cone('square-epigraph',dict(Kind='square-epigraph',Dimension=2),{(1,1):{0:one},(1,2):{x:one},(2,2):{s:one}})
    save_cone('square-secant',dict(Kind='square-secant',Dimension=1),{(1,1):{x:{1:CAP},s:{1:Q(-1)}}})
    dump(OUT/'objective-K.json',enc(lift(objective)));dump(OUT/'objective-x.json',enc({x:one}));dump(OUT/'field-inventory.json',dict(Generators=sorted(generators)))
    dump(OUT/'coordinate-map.json',dict(OriginalToCompact=sorted(index.items()),X=x,Square=s,Products=sorted(products.items()),Columns=n,EqualityActiveColumns=sorted(active),ConeOnlyColumns=sorted(set(range(1,n+1))-active)))
    result=dict(Passed=True,Source='same-source exact native9 symbolic exports',PolynomialReports=157,OriginalEquations=equations,ProductEqualities=product_eq,Equations=equations+product_eq,OriginalCoordinates=len(original),Products=len(products),AffectedOriginalCoordinates=sorted(affected),Columns=n,GramSpecializationChecks=gram_checks,EqualitySpecialization=comparison,LocalizerPairs=len(localizers),Cones=cones,CoordinateMapSHA256=sha(OUT/'coordinate-map.json'),EquationsSHA256=sha(OUT/'equations.jsonl'),Seconds=time.time()-began,PhysicalFeasiblePointsEmbedExactly=True,RelaxationRankOneConditionRequiredForPhysicalTip=True)
    dump(OUT/'result.json',result);print(json.dumps({k:v for k,v in result.items() if k not in ['Cones','GramSpecializationChecks']}),flush=True)
if __name__=='__main__':main()
