"""Public modular/exact elimination order, restricted to linear high columns.

The RHS is an exact polynomial in retained low moments and the radius.
Residual polynomial equations are retained, never lifted or discarded.
"""
import argparse,hashlib,importlib.util,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('higher_component_field',str(ROOT/'numerics/modular-exact.py'))
E=importlib.util.module_from_spec(spec);spec.loader.exec_module(E)

def axpy(dest,source,factor,sign=1):
    for j,a in source.items():
        value=E.add(dest.get(j,{}),E.mul(factor,a),sign)
        if value:dest[j]=value
        else:dest.pop(j,None)

def scaled(v,c):return {j:E.mul(a,c) for j,a in v.items() if a}
def neg(v):return {j:{d:-q for d,q in a.items()} for j,a in v.items()}
def decode_rhs(rows):return {(r['RadiusPower'],tuple(r['Factors'])):E.decode(r['Coefficient']) for r in rows}
def encode_rhs(rhs):return [dict(RadiusPower=rp,Factors=list(fs),Coefficient=E.encode(a)) for (rp,fs),a in sorted(rhs.items())]

def read_rows(path):
    for line in Path(path).open():
        r=json.loads(line)
        yield r,{j:E.decode(a) for j,a in zip(r['HighIndices'],r['HighCoefficients'])},decode_rhs(r['PolynomialRHS'])

def project(rows,p,roots):
    basis={};pivots=[]
    for ordinal,(_,row,_) in enumerate(rows,1):
        v={j:E.residue(a,p,roots) for j,a in row.items()};v={j:a for j,a in v.items() if a}
        while v:
            c=min(v)
            if c not in basis:
                inverse=pow(v[c],p-2,p);basis[c]={j:a*inverse%p for j,a in v.items()};pivots.append([ordinal,c]);break
            coefficient=v[c]
            for j,a in basis[c].items():
                value=(v.get(j,0)-coefficient*a)%p
                if value:v[j]=value
                else:v.pop(j,None)
    return dict(Prime=p,Roots=roots,Rank=len(basis),Pivots=pivots)

def forward(rows,selected,emit_residual,report=None):
    wanted=dict(selected['Pivots']);basis={};traces={};pivots=[]
    for ordinal,(meta,row,rhs) in enumerate(rows,1):
        high=dict(row);poly=dict(rhs);trace=[];pivoted=False
        while high:
            c=min(high)
            if c not in basis:
                assert wanted.get(ordinal)==c,('modular/exact pivot mismatch',ordinal,c)
                denominator=high[c];inverse=E.inv(denominator)
                basis[c]=(scaled(high,inverse),scaled(poly,inverse))
                traces[c]=dict(SourceRow=ordinal,Subtractions=trace,Normalization=E.encode(denominator))
                pivots.append([ordinal,c]);pivoted=True;break
            coefficient=high[c];trace.append([c,E.encode(coefficient)])
            bh,br=basis[c];axpy(high,bh,coefficient,-1);axpy(poly,br,coefficient,-1)
        emit_residual(ordinal,{} if pivoted else poly,meta)
        if report and ordinal%32==0:report('exact-high-column-elimination',Rows=ordinal,Rank=len(basis))
    assert pivots==selected['Pivots'],'unreplayed modular pivot'
    return basis,traces

def substitute(high,rhs,mapping):
    ah={};ar=dict(rhs)
    for j,c in high.items():
        if j in mapping:
            h,r=mapping[j];axpy(ah,h,c);axpy(ar,r,c)
        else:axpy(ah,{j:c},E.ONE)
    return ah,ar

def back_substitute(basis):
    mapping={}
    for c in sorted(basis,reverse=True):
        high,rhs=basis[c]
        mapping[c]=substitute(neg({j:a for j,a in high.items() if j!=c}),neg(rhs),mapping)
    return mapping

def hashfile(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024**2),b''):h.update(chunk)
    return h.hexdigest()

def self_test():
    from fractions import Fraction as Q
    one=E.ONE;minus={1:Q(-1)};two={1:Q(2)};quad=(0,(1,1));linear=(0,(1,))
    cases=[
      [({}, {100:one,101:one},{quad:one}),({}, {100:one,101:minus},{quad:minus}),({}, {100:one},{linear:one})],
      [({}, {100:one,101:one},{quad:one}),({}, {100:two,101:two},{quad:two})],
      [({}, {100:{2:Q(1)},101:one},{quad:one}),({}, {100:one,101:{2:Q(1)}},{linear:one})],
    ]
    for rows in cases:
        gens=sorted({g for _,a,_ in rows for c in a.values() for d in c for g in E.factor(d)})
        selected=[project(iter(rows),p,r) for p,r in E.embeddings(gens)]
        assert all(v['Pivots']==selected[0]['Pivots'] for v in selected)
        residuals=[];basis,_=forward(iter(rows),selected[0],lambda ordinal,poly,meta:residuals.append(poly));mapping=back_substitute(basis)
        for (_,a,r),expected in zip(rows,residuals):
            h,p=substitute(a,r,mapping);assert not h and p==expected
    # First system explicitly gives x=0, y=-q^2 and retains q=0 as a residual.
    selected=project(iter(cases[0]),*E.embeddings([])[0]);res=[]
    basis,_=forward(iter(cases[0]),selected,lambda ordinal,poly,meta:res.append(poly));mapping=back_substitute(basis)
    assert mapping[100]==({},{}) and mapping[101]==({},{quad:minus}) and res[-1]=={linear:one}
    return dict(Passed=True,Systems=3,PrimeImages=9,RankDeficiencyTested=True,QuadraticProductsRetained=True,NonzeroResidualRetained=True,ExactRadicalsTested=True)

def run(path,out,report=None):
    path=Path(path);out=Path(out);start=time.time()
    generators=sorted({g for _,row,_ in read_rows(path) for a in row.values() for d in a for g in E.factor(d)})
    projections=[]
    for p,roots in E.embeddings(generators):
        if report:report('modular-high-column-projection',Prime=p)
        projections.append(project(read_rows(path),p,roots))
    assert all(p['Pivots']==projections[0]['Pivots'] for p in projections),'independent-prime pivot mismatch'
    residual_path=out.with_suffix('.residuals.jsonl');count=[0];nonzero=[0]
    with residual_path.open('w') as stream:
        def emit(ordinal,poly,meta):
            stream.write(json.dumps(dict(SourceRow=ordinal,PolynomialRHS=encode_rhs(poly),TaskID=meta.get('TaskID'),OriginalOrdinal=meta.get('OriginalOrdinal'),Component=meta.get('Component')),separators=(',',':'))+'\n')
            count[0]+=1;nonzero[0]+=bool(poly)
        basis,traces=forward(read_rows(path),projections[0],emit,report)
    basis_path=out.with_suffix('.basis.jsonl')
    with basis_path.open('w') as stream:
        for c,(high,rhs) in sorted(basis.items()):
            stream.write(json.dumps(dict(Pivot=c,HighTerms=[[j,E.encode(a)] for j,a in sorted(high.items())],PolynomialRHS=encode_rhs(rhs),Trace=traces[c]),separators=(',',':'))+'\n')
    mapping=back_substitute(basis);del basis,traces
    map_path=out.with_suffix('.map.jsonl')
    with map_path.open('w') as stream:
        for c,(high,rhs) in sorted(mapping.items()):
            stream.write(json.dumps(dict(OriginalHighCoordinate=c,HighTerms=[[j,E.encode(a)] for j,a in sorted(high.items())],PolynomialRHS=encode_rhs(rhs)),separators=(',',':'))+'\n')
    checked=0
    with residual_path.open() as stream:
        for _,high,rhs in read_rows(path):
            saved=json.loads(next(stream));checked+=1;assert saved['SourceRow']==checked
            a,r=substitute(high,rhs,mapping)
            assert not a and r==decode_rhs(saved['PolynomialRHS']),('exact original polynomial replay failed',checked)
            if report and checked%32==0:report('exact-original-polynomial-replay',Rows=checked,Rank=len(mapping))
        assert not stream.read()
    assert checked==count[0]
    result=dict(Passed=True,InputSHA256=hashfile(path),Rows=checked,HighRank=len(mapping),Projections=projections,NonzeroPolynomialResidualRows=nonzero[0],OriginalPolynomialRowsReplayedExactly=True,PolynomialResidualsMustBeRetained=True,NoIndependentProductCoordinates=True,RadiusRemainsParameter=True,EqualityScaling=False,Files=[dict(Path=str(p),SHA256=hashfile(p)) for p in (basis_path,map_path,residual_path)],Full769EEBModelReady=False,Seconds=time.time()-start)
    out.write_text(json.dumps(result,separators=(',',':')));return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('input',nargs='?');p.add_argument('output',nargs='?');a=p.parse_args()
    if a.self_test:print(json.dumps(self_test()),flush=True)
    else:
        def report(stage,**kw):
            target=Path(a.output+'.status.json');tmp=target.with_suffix('.tmp');tmp.write_text(json.dumps(dict(Stage=stage,Time=time.time(),**kw)));tmp.replace(target)
        result=run(a.input,a.output,report);print(json.dumps({k:v for k,v in result.items() if k!='Projections'}),flush=True)
