"""Exact Gram substitution and common-kernel removal; final high-precision PMP export."""
import argparse
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import time
from decimal import Decimal, localcontext
from functools import lru_cache
from pathlib import Path

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'reduction/reduced-model'
spec=importlib.util.spec_from_file_location('bfss_reduction_engine',str(ROOT/'modular-exact.py'))
E=importlib.util.module_from_spec(spec);sys.modules[spec.name]=E;spec.loader.exec_module(E)


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1048576),b''):h.update(block)
    return h.hexdigest()


def read(path):return json.loads(Path(path).read_text())


def field_row(doc):
    out={j:E.decode(v) for j,v in zip(doc['Indices'],doc['Coefficients']) if v}
    if doc['Constant']:out[0]=E.decode(doc['Constant'])
    return out


def encoded_row(row):return [[j,E.encode(a)] for j,a in sorted(row.items()) if a]


def coordinate_map(needed):
    manifest=read(ROOT/'reduction/components/manifest.json');mapping={};proofs=[]
    for component in manifest['Components']:
        if not needed.intersection(component['Variables']):continue
        report=read(ROOT/'reduction/components'/('result-{:05d}.json'.format(component['Component'])))
        assert report['Passed'] and report['ExactOriginalEquationsVerified']
        path=Path(report['OriginalCoordinateMapPath']);h=hashlib.sha256()
        with path.open('rb') as stream:
            for line in stream:
                h.update(line)
                head=line.split(b',',1)[0]
                if head.startswith(b'{"OriginalCoordinate"'):
                    j=int(head.rsplit(b':',1)[1])
                    if j not in needed:continue
                doc=json.loads(line);j=doc['OriginalCoordinate']
                if j in needed:
                    assert j not in mapping
                    mapping[j]={k:E.decode(a) for k,a in doc['Terms']}
        assert h.hexdigest()==report['OriginalCoordinateMapSHA256']
        proofs.append(dict(Component=component['Component'],MapSHA256=h.hexdigest()))
    return mapping,proofs


def common_face(entries,n):
    """F(y) = R.T F(y)[P,P] R, proved by an exact common-kernel check."""
    stack={}
    for (i,j),row in entries.items():
        for k,a in row.items():
            stack.setdefault((k,i),{})[j]=a
            if i!=j:stack.setdefault((k,j),{})[i]=a
    vectors=[(key,row) for key,row in sorted(stack.items())]
    generators=sorted({g for _,row in vectors for a in row.values() for d in a for g in E.factor(d)})
    prime,roots=E.embeddings(generators,1)[0]
    modular={};selected=[]
    for key,row in vectors:
        v={j:E.residue(a,prime,roots) for j,a in row.items()};v={j:a for j,a in v.items() if a}
        while v:
            c=min(v)
            if c not in modular:
                scale=pow(v[c],prime-2,prime);modular[c]={j:a*scale%prime for j,a in v.items()};selected.append((key,row));break
            scale=v[c]
            for j,a in modular[c].items():
                value=(v.get(j,0)-scale*a)%prime
                if value:v[j]=value
                else:v.pop(j,None)
        if len(modular)==n:
            return list(range(1,n+1)),dict(Rank=n,Nullity=0,Prime=prime,FullRankModularMinorWitness=[list(key) for key,_ in selected],ExactKernelVerified=True)
    basis={}
    for key,row in selected:
        v=dict(row)
        while v:
            c=min(v)
            if c not in basis:
                inverse=E.inv(v[c]);basis[c]={j:E.mul(a,inverse) for j,a in v.items()};break
            scale=v[c]
            for j,a in basis[c].items():
                value=E.add(v.get(j,{}),E.mul(scale,a),-1)
                if value:v[j]=value
                else:v.pop(j,None)
    assert len(basis)==len(modular)
    mapping=E.back_substitute(basis);pivots=sorted(basis)
    free=[j for j in range(1,n+1) if j not in basis]
    kernels=[{j:E.ONE,**{p:mapping[p][j] for p in pivots if j in mapping[p]}} for j in free]
    for key,row in vectors:
        for kernel in kernels:
            value={}
            for j,a in row.items():
                if j in kernel:value=E.add(value,E.mul(a,kernel[j]))
            assert not value,('unverified Gram common kernel',key)
    reconstruction=[]
    for p in pivots:
        r={p:E.ONE}
        for j,a in mapping[p].items():r[j]={d:-q for d,q in a.items()}
        reconstruction.append(encoded_row(r))
    return pivots,dict(Rank=len(pivots),Nullity=len(free),Prime=prime,
                      Kernel=[encoded_row(k) for k in kernels],ReconstructionR=reconstruction,
                      ExactKernelVerified=True,Congruence='F=R^T F[P,P] R',
                      DualLift='embed reduced dual PSD matrix on original principal coordinates P')


def reduce_block(number):
    OUT.mkdir(exist_ok=True);start=time.time()
    source=ROOT/'reduction/exact'/('block-{:02d}-cone.jsonl'.format(number))
    report=read(ROOT/'reduction/exact'/('block-{:02d}-result.json'.format(number)))
    assert report['Passed'] and digest(source)==report['ConeJSONLSHA256']
    gmp=os.environ.get('BFSS_GMP_GRAM_SUBSTITUTION')=='1'
    if gmp:
        assert read(ROOT/'reduction/fast-projection/gram-substitution-validation.json')['Passed']
        existing=OUT/('block-{:02d}-result.json'.format(number));old_path=OUT/('block-{:02d}.jsonl'.format(number))
        if existing.exists():
            old=read(existing)
            if old.get('Passed') and old['SourceSHA256']==report['ConeJSONLSHA256'] and digest(old_path)==old['ReducedBlockSHA256']:
                print(json.dumps(dict(ReusedVerifiedBlock=number)),flush=True);return
        first=read(ROOT/'reduction/components/result-00000.json');second=read(ROOT/'reduction/components/result-00001.json')
        assert first['Passed'] and second['Passed'] and first['ExactOriginalEquationsVerified'] and second['ExactOriginalEquationsVerified']
        assert digest(second['RationalGaugeMapPath'])==second['RationalGaugeMapSHA256'] and digest(first['OriginalCoordinateMapPath'])==first['OriginalCoordinateMapSHA256']
        derived=OUT/('block-{:02d}-GMP-full.jsonl'.format(number));receipt=OUT/('block-{:02d}-GMP-substitution.json'.format(number))
        subprocess.check_call([str(ROOT/'reduction/fast-projection/gram-substitute'),str(source),str(ROOT/'reduction/fast-projection/component-1-gauge.json'),str(ROOT/'reduction/crt/manifest.json'),second['RationalGaugeMapPath'],first['OriginalCoordinateMapPath'],str(derived),str(receipt)])
        substitution=read(receipt);assert substitution['Passed'] and substitution['SourceRows']==report['ConeRows']
        proofs=[dict(Component=i,MapSHA256=r['OriginalCoordinateMapSHA256']) for i,r in enumerate([first,second])];entries={}
        with derived.open() as stream:
            header=json.loads(next(stream))
            for line in stream:
                doc=json.loads(line);key=(doc['I'],doc['J']);assert key not in entries;entries[key]={j:E.decode(a) for j,a in doc['Terms']}
    else:
        needed=set()
        with source.open() as stream:
            header=json.loads(next(stream))
            for line in stream:needed.update(json.loads(line)['Indices'])
        mapping,proofs=coordinate_map(needed);entries={}
        with source.open() as stream:
            next(stream)
            for line in stream:
                doc=json.loads(line);key=(doc['I'],doc['J']);assert key not in entries
                row=E.substitute(field_row(doc),mapping)
                if row:entries[key]=row
    active=sorted({j for key in entries for j in key});renumber={j:i+1 for i,j in enumerate(active)}
    compressed={(renumber[i],renumber[j]):r for (i,j),r in entries.items()}
    pivots,face=common_face(compressed,len(active)) if active else ([],dict(Rank=0,Nullity=0,ExactKernelVerified=True))
    selected=[active[j-1] for j in pivots];lookup={j:i+1 for i,j in enumerate(selected)}
    path=OUT/('block-{:02d}.jsonl'.format(number));temporary=path.with_suffix('.tmp')
    with temporary.open('w') as stream:
        stream.write(json.dumps(dict(Block=number,Dimension=len(selected),OriginalDimension=header['Dimension'],OriginalPrincipalCoordinates=selected,FaceProof=face,CoordinateMapProofs=proofs),separators=(',',':'))+'\n')
        for (i,j),row in sorted(entries.items()):
            if i in lookup and j in lookup:
                stream.write(json.dumps(dict(I=lookup[i],J=lookup[j],Terms=encoded_row(row)),separators=(',',':'))+'\n')
    temporary.replace(path)
    result=dict(Passed=True,Block=number,OriginalDimension=header['Dimension'],ReducedDimension=len(selected),
                SourceSHA256=report['ConeJSONLSHA256'],ReducedBlockSHA256=digest(path),ExactCommonKernelVerified=True,Seconds=time.time()-start)
    (OUT/('block-{:02d}-result.json'.format(number))).write_text(json.dumps(result,indent=2))
    print(json.dumps(result),flush=True)


@lru_cache(maxsize=32768)
def decimal_coefficient(encoded):
    with localcontext() as context:
        context.prec=390
        value=sum((Decimal(a)/Decimal(b))*decimal_radical(d) for d,a,b in encoded)
        return '0' if not value else format(value,'.350e')


@lru_cache(maxsize=8192)
def decimal_radical(d):
    with localcontext() as context:
        context.prec=390
        return Decimal(d).sqrt()


def write_pmp(path,objective,free,block_paths,sign):
    with Path(path).open('w') as out:
        out.write('{"objective":')
        coefficients=[objective.get(0,{})]+[objective.get(j,{}) for j in free]
        json.dump([decimal_coefficient(tuple(tuple(x) for x in E.encode({d:sign*q for d,q in a.items()}))) for a in coefficients],out,separators=(',',':'))
        out.write(',"normalization":');json.dump(['1']+['0']*len(free),out,separators=(',',':'))
        out.write(',"PositiveMatrixWithPrefactorArray":[');first=True
        for path in block_paths:
            with Path(path).open() as stream:
                header=json.loads(next(stream));n=header['Dimension'];entries={}
                for line in stream:
                    doc=json.loads(line);row={j:decimal_coefficient(tuple(tuple(x) for x in a)) for j,a in doc['Terms']};entries[(doc['I'],doc['J'])]=row
            if n==0:continue
            if not first:out.write(',')
            first=False;out.write('{"polynomials":[')
            for i in range(1,n+1):
                if i>1:out.write(',')
                out.write('[')
                for j in range(1,n+1):
                    if j>1:out.write(',')
                    row=entries.get((min(i,j),max(i,j)),{})
                    json.dump([[row.get(k,'0')] for k in [0]+free],out,separators=(',',':'))
                out.write(']')
            out.write(']}')
        out.write(']}')


def write_sdpa(path,objective,free,block_paths,sign):
    """SDPB SDPA mode minimizes c.x with X=sum(F_i*x_i)-F_0 PSD."""
    blocks=[]
    for block_path in block_paths:
        with Path(block_path).open() as stream:header=json.loads(next(stream))
        if header['Dimension']:blocks.append((block_path,header['Dimension']))
    positions={j:i+1 for i,j in enumerate(free)}
    def decimal(a,s=1):
        return decimal_coefficient(tuple(tuple(t) for t in E.encode({d:s*q for d,q in a.items()})))
    targets=[(path,sign)] if not isinstance(path,dict) else [(path['lower'],1),(path['upper'],-1)]
    streams=[Path(target).open('w') for target,s in targets]
    try:
        for out,(target,s) in zip(streams,targets):
            out.write('* sdpb.objectiveConst '+decimal(objective.get(0,{}),s)+'\n')
            out.write(str(len(free))+'\n'+str(len(blocks))+'\n')
            out.write(' '.join(str(n) for _,n in blocks)+'\n')
            out.write(' '.join(decimal(objective.get(j,{}),s) for j in free)+'\n')
        for number,(block_path,n) in enumerate(blocks,1):
            with Path(block_path).open() as stream:
                next(stream)
                for line in stream:
                    doc=json.loads(line);i,j=doc['I'],doc['J'];assert 1<=i<=j<=n
                    for coordinate,a in doc['Terms']:
                        index=positions[coordinate] if coordinate else 0
                        value=decimal(E.decode(a),1 if coordinate else -1)
                        if value!='0':
                            rendered='{} {} {} {} {}\n'.format(index,number,i,j,value)
                            for out in streams:out.write(rendered)
    finally:
        for out in streams:out.close()
    return [n for _,n in blocks]


def finalize():
    OUT.mkdir(exist_ok=True);start=time.time();manifest=read(ROOT/'reduction/components/manifest.json')
    assert read(ROOT/'audit/summary.json')['Passed'] and read(ROOT/'equations/global-result.json')['Passed']
    assert all(read(ROOT/'gram'/('block-{:02d}-result.json'.format(b)))['Passed'] for b in range(1,29))
    ranks=0
    for c in manifest['Components']:
        r=read(ROOT/'reduction/components'/('result-{:05d}.json'.format(c['Component'])))
        assert r['Passed'] and r['ExactOriginalEquationsVerified'] and r['Rows']==c['Rows'];ranks+=r['Rank']
    block_paths=[];free=set();sizes=[]
    for number in range(1,29):
        path=OUT/('block-{:02d}.jsonl'.format(number));r=read(OUT/('block-{:02d}-result.json'.format(number)))
        assert r['Passed'] and r['ExactCommonKernelVerified'] and digest(path)==r['ReducedBlockSHA256'];block_paths.append(path);sizes.append(r['ReducedDimension'])
        with path.open() as stream:
            next(stream)
            for line in stream:free.update(j for j,a in json.loads(line)['Terms'] if j)
    objective_doc=read(ROOT/'reduction/exact/objective.json');mapping,proofs=coordinate_map(set(objective_doc['Indices']))
    objective=E.substitute(field_row(objective_doc),mapping);free.update(j for j in objective if j);free=sorted(free)
    (OUT/'coordinate-and-objective.json').write_text(json.dumps(dict(OriginalFreeCoordinateIndices=free,Objective=encoded_row(objective),ObjectiveExpression='K=-PP/2',X2ExactRational=[2,5],CoordinateMapProofs=proofs),separators=(',',':')))
    artifacts={}
    targets={direction:OUT/(direction+'.dat-s') for direction in ['lower','upper']}
    solver_sizes=write_sdpa(targets,objective,free,block_paths,1)
    for direction,path in targets.items():artifacts[direction]=dict(Path=str(path),SHA256=digest(path),Bytes=path.stat().st_size)
    result=dict(Passed=True,ReadyForSDPB=True,FormalSDPBStarted=False,InputFormat='SDPA sparse',Equalities=manifest['EqualityRows'],ExactEqualityRank=ranks,OriginalActiveEqualityCoordinates=manifest['ActiveOriginalVariables'],ReducedSDPBVariables=len(free),ReducedPSDBlockDimensions=sizes,SolverPSDBlockDimensions=solver_sizes,Blocks=28,SDPA=artifacts,PrecisionBits=1024,DecimalDigits=350,SourceGenerationFiles=151951,AllOriginalEqualitiesVerifiedExactly=True,AllGramCommonKernelsVerifiedExactly=True,X2ExactRational=[2,5],Objective='K=-PP/2 lower and upper',OriginalCoordinateAuditRequired=True,Seconds=time.time()-start)
    (OUT/'result.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['block','finalize']);parser.add_argument('--block',type=int)
    args=parser.parse_args()
    if args.mode=='block':reduce_block(args.block or int(os.environ['SLURM_PROCID'])+1)
    else:finalize()
