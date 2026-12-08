"""Byte-preserving equation permutation using verified native9 source order."""
import collections,hashlib,json,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent;LIFT=ROOT/'lifted';EX=ROOT/'exact';REF=ROOT.parent/'largeN-native9-x0p356-20261126-v1';BIN=REF/'reduction/fast-projection'
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def key(d):return tuple(d.get(k) for k in ['Kind','TaskID','Ordinal','Component','Block','I','J'])
began=time.time();lift=read(LIFT/'result.json');original=LIFT/'equations.jsonl';assert sha(original)==lift['EquationsSHA256'];buckets=collections.defaultdict(collections.deque);extra=[];before=collections.Counter();after=collections.Counter();count=0
with original.open('rb') as f:
    for line in f:
        before[hashlib.sha256(line).digest()]+=1;d=json.loads(line)
        if d.get('Kind')=='x-times-parameter-free-equality':extra.append(line)
        else:buckets[key(d)].append(line)
ordered=EX/'ordered-native-equations.jsonl'
with ordered.open('wb') as target:
    for component in [0,1]:
        with (REF/'reduction/native9-projection-preflight'/('component-{}-native9.jsonl'.format(component))).open() as f:
            for line in f:
                k=key(json.loads(line));assert buckets[k],('missing metadata bucket',k);data=buckets[k].popleft();target.write(data);after[hashlib.sha256(data).digest()]+=1;count+=1
    assert all(not b for b in buckets.values())
    for data in extra:target.write(data);after[hashlib.sha256(data).digest()]+=1;count+=1
assert before==after and count==lift['Equations'];rational=EX/'ordered-rational-equations.jsonl';subprocess.check_call([str(v) for v in [BIN/'rational-gauge-input',ordered,EX/'gauge.json',rational,EX/'ordered-rational-input-result.json']]);assert read(EX/'ordered-rational-input-result.json')['Passed']
report=dict(Passed=True,AllEquationBytesPreservedWithMultiplicities=True,Rows=count,OriginalSHA256=sha(original),OrderedNativeSHA256=sha(ordered),OrderedRationalSHA256=sha(rational),Seconds=time.time()-began);(EX/'order-permutation.json').write_text(json.dumps(report,indent=2));p=read(EX/'primes.json')[0];result=EX/('ordered-pilot-prime-{}.json'.format(p));subprocess.check_call([str(v) for v in [BIN/'modular-fast-prefix',rational,p,result,0,lift['Columns'],'force-final']]);d=read(result);assert d['Passed'] and d['ReducedEchelon'] and d['Rows']==count;print(json.dumps(dict(Reorder=report,ModularPilot={k:v for k,v in d.items() if k not in ['Pivots','Generators']})),flush=True)
