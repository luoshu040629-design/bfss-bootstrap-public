"""Modular rational gauge, CRT with held-out prime, and exact all-row check."""
import argparse,hashlib,importlib.util,json,os,struct,subprocess,time
from fractions import Fraction
from pathlib import Path
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'exact';LIFT=ROOT/'lifted';REF=ROOT.parent/'largeN-native9-x0p356-20261126-v1';BIN=REF/'reduction/fast-projection'
def loadmod(name,file):
    s=importlib.util.spec_from_file_location(name,ROOT/file);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
C=loadmod('crt','crt-reconstruction.py');E=loadmod('engine','modular-exact.py')
def read(p):return json.loads(Path(p).read_text())
def sha(p):return C.digest(p)
def dump(p,d):Path(p).write_text(json.dumps(d,indent=2))
def command(args):subprocess.check_call([str(x) for x in args])
def setup():
    OUT.mkdir(exist_ok=True);report=read(LIFT/'result.json');assert report['Passed'] and sha(LIFT/'equations.jsonl')==report['EquationsSHA256']
    with (LIFT/'equations.jsonl').open() as f:actual=sum(1 for unused in f)
    if actual!=report['Equations']:
        assert report['OriginalEquations']<=actual<report['Equations']
        old=sha(LIFT/'equations.jsonl');temp=LIFT/'equations-buffer-fixed.jsonl'
        with (LIFT/'equations.jsonl').open() as f,temp.open('w') as target:
            for unused in range(report['OriginalEquations']):target.write(next(f))
            target.write((LIFT/'product-equations.jsonl').read_text())
        with temp.open() as f:assert sum(1 for unused in f)==report['Equations']
        temp.replace(LIFT/'equations.jsonl');report.update(EquationsSHA256=sha(LIFT/'equations.jsonl'),ProductEqualityBufferRepair=dict(PreviousSHA256=old,PreviousRows=actual,CompleteRows=report['Equations']));dump(LIFT/'result.json',report)
    command([BIN/'exact-gauge',LIFT/'equations.jsonl',LIFT/'field-inventory.json',OUT/'gauge.json']);g=read(OUT/'gauge.json');assert g['ExactRationalGauge'] and g['IntrinsicFieldRank']==0
    # Coordinates appearing only in cones are independent and have rational gauge.
    coords=read(LIFT/'coordinate-map.json');present={j for j,w in g['VariableWeightMasks']};missing=sorted(set(range(1,coords['Columns']+1))-present);assert missing==coords['ConeOnlyColumns']
    g['AdditionalConeOnlyVariables']=missing;g['VariableWeightMasks']+= [[j,0] for j in missing];g['VariableWeightMasks'].sort();dump(OUT/'gauge.json',g)
    command([BIN/'rational-gauge-input',LIFT/'equations.jsonl',OUT/'gauge.json',OUT/'rational-equations.jsonl',OUT/'rational-input-result.json']);assert read(OUT/'rational-input-result.json')['Passed']
    primes=[];p=1048573
    while len(primes)<17:
        if E.prime(p):primes.append(p)
        p-=2
    dump(OUT/'primes.json',primes);dump(OUT/'setup-result.json',dict(Passed=True,Primes=primes,RationalInputSHA256=sha(OUT/'rational-equations.jsonl'),LiftedInputSHA256=sha(LIFT/'equations.jsonl'),Columns=coords['Columns'],ConeOnlyVariables=missing,ExactRationalGauge=True))
def modular(rank):
    setup=read(OUT/'setup-result.json');p=setup['Primes'][rank];target=OUT/('prime-{}.json'.format(p))
    command([BIN/'modular-fast-prefix',OUT/'rational-equations.jsonl',p,target,0,setup['Columns'],'force-final'])
    report=read(target);assert report['Passed'] and report['ReducedEchelon'];report.update(InputSHA256=setup['RationalInputSHA256'],BasisSHA256=sha(str(target)+'.basis.bin'));dump(target,report)
def recover():
    began=time.time();setup=read(OUT/'setup-result.json');primes=setup['Primes'];reports=[read(OUT/('prime-{}.json'.format(p))) for p in primes];reference=reports[0]
    assert all(r['Passed'] and r['ReducedEchelon'] and r['Rank']==reference['Rank'] and r['Pivots']==reference['Pivots'] and r['InputSHA256']==setup['RationalInputSHA256'] for r in reports)
    assert sha(OUT/'rational-equations.jsonl')==setup['RationalInputSHA256']
    free=sorted(set(range(1,setup['Columns']+1))-{p for row,p in reference['Pivots']});g=read(OUT/'gauge.json');masks=dict(g['VariableWeightMasks']);masks[0]=0;gens=g['Generators'];weights=[C.product(g for i,g in enumerate(gens) if mask&(1<<i)) for mask in range(1<<len(gens))]
    binary=[]
    for p,r in zip(primes,reports):
        data=(OUT/('prime-{}.json.basis.bin'.format(p))).read_bytes();assert hashlib.sha256(data).hexdigest()==r['BasisSHA256'];assert struct.unpack_from('<IIQ',data,0)==(0x01020304,p,reference['Rank']);binary.append(data)
    positions=[16]*len(primes);reconstructor=C.Reconstructor(primes);count=0
    with (OUT/'rational-map.jsonl.tmp').open('w') as rational,(OUT/'native-map.jsonl.tmp').open('w') as native:
        for step,(row,pivot) in enumerate(reference['Pivots']):
            residues={}
            for t,(p,data) in enumerate(zip(primes,binary)):
                ordinal,column,length=struct.unpack_from('<QIQ',data,positions[t]);positions[t]+=20;assert [ordinal,column]==[row,pivot];own=False
                for col,value in struct.iter_unpack('<II',data[positions[t]:positions[t]+length*8]):
                    if col==pivot:assert value==1;own=True;continue
                    assert col==0 or col in free
                    residues.setdefault(col,[0]*len(primes))[t]=value
                positions[t]+=length*8;assert own
            qr=[];nr=[]
            for col,values in sorted(residues.items()):
                a,b=reconstructor.coefficient(tuple(values));a=-a
                if not a:continue
                qr.append([col,str(a),str(b)]);pm,fm=masks[pivot],masks[col];q=Fraction(a*weights[pm&fm],b*weights[fm]);nr.append([col,[[weights[pm^fm],str(q.numerator),str(q.denominator)]]]);count+=1
            rational.write(json.dumps(dict(OriginalCoordinate=pivot,Terms=qr),separators=(',',':'))+'\n');native.write(json.dumps(dict(OriginalCoordinate=pivot,Terms=nr),separators=(',',':'))+'\n')
            if step%500==0:dump(OUT/'recovery-progress.json',dict(PivotRows=step+1,Total=reference['Rank'],RecoveredCoefficients=count,Seconds=time.time()-began))
    assert all(pos==len(data) for pos,data in zip(positions,binary))
    for name in ['rational-map','native-map']:(OUT/(name+'.jsonl.tmp')).replace(OUT/(name+'.jsonl'))
    (OUT/'zero-map.jsonl').write_text('')
    result=dict(Passed=True,Rank=reference['Rank'],Rows=reference['Rows'],OriginalFreeCoordinateIndices=free,FreeVariables=len(free),Primes=primes,HeldOutPrime=primes[-1],RecoveryModulusBits=reconstructor.modulus.bit_length(),RecoveredCoefficients=count,RationalMapSHA256=sha(OUT/'rational-map.jsonl'),NativeMapSHA256=sha(OUT/'native-map.jsonl'),InputSHA256=setup['LiftedInputSHA256'],ExactOriginalVerificationRequired=True,Seconds=time.time()-began)
    dump(OUT/'manifest.json',result);print(json.dumps(result),flush=True)
def verify(rank,parts):
    manifest=read(OUT/'manifest.json');assert sha(LIFT/'equations.jsonl')==manifest['InputSHA256'] and sha(OUT/'rational-map.jsonl')==manifest['RationalMapSHA256']
    command([BIN/'exact-verify',LIFT/'equations.jsonl',OUT/'gauge.json',OUT/'manifest.json',OUT/'rational-map.jsonl',rank,parts,OUT/('verify-{:03d}.json'.format(rank))])
def gate(parts):
    m=read(OUT/'manifest.json');reports=[read(OUT/('verify-{:03d}.json'.format(k))) for k in range(parts)];assert all(r['Passed'] and r['AllConstantAndFreeCoefficientsExactlyZero'] and r['OriginalRadicalPhasesRechecked'] for r in reports);assert sum(r['RowsCheckedExactly'] for r in reports)==m['Rows']
    result=dict(Passed=True,AllOriginalEqualitiesVerifiedExactly=True,Rows=m['Rows'],Rank=m['Rank'],FreeVariables=m['FreeVariables'],RationalMapSHA256=sha(OUT/'rational-map.jsonl'),NativeMapSHA256=sha(OUT/'native-map.jsonl'),LiftedInputSHA256=sha(LIFT/'equations.jsonl'),CompletenessProof='modular rank lower bound and exact affine parametrization of dimension columns minus rank',HeldOutPrime=m['HeldOutPrime']);dump(OUT/'gate.json',result);print(json.dumps(result),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['setup','modular','recover','verify','gate']);p.add_argument('--rank',type=int);p.add_argument('--parts',type=int,default=24);a=p.parse_args();rank=a.rank if a.rank is not None else int(os.environ.get('SLURM_PROCID','0'))
    if a.mode=='setup':setup()
    elif a.mode=='modular':modular(rank)
    elif a.mode=='recover':recover()
    elif a.mode=='verify':verify(rank,a.parts)
    else:gate(a.parts)
