"""Export audited high-weight real Gram coefficients, without new tensor evaluation.

The coordinates and adjoint recipe are exactly those of the existing Ward
columns. This is an assembly step, not an SDP or an independent Ward system.
"""
import gzip
import hashlib
import importlib.util
import json
import os
import sys
import time
import traceback
from pathlib import Path

R = Path(__file__).resolve().parent
OUT = R / 'full-generation-20261130'
OUT.mkdir(exist_ok=True)
tag = sys.argv[1]
assert len(tag.split('-')) == 3 and all(x.isdigit() for x in tag.split('-'))
grade = list(map(int, tag.split('-')))
assert sum(x*y for x, y in zip(grade, [2, 4, 3])) > 14
prefix = OUT / ('gram-' + tag)
start = time.monotonic()

def read(p):
    return json.loads((R / p).read_text())

def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''):
            h.update(b)
    return h.hexdigest()

def save(suffix, data):
    p = Path(str(prefix) + suffix)
    t = p.with_name(p.name + '.%d.tmp' % os.getpid())
    t.write_text(json.dumps(data, separators=(',', ':')))
    t.replace(p)

def progress(stage, **kw):
    save('.progress.json', dict(Stage=stage, Grade=grade,
         JobID=os.environ.get('SLURM_JOB_ID'), Seconds=time.monotonic()-start, **kw))

def module(name, file):
    s = importlib.util.spec_from_file_location(name, R / file)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m

def main():
    cfg = read('full-generation-20261130/config.json')
    for name, h in cfg['Sources'].items():
        assert sha(R / name) == h, ('source changed', name)
    receipt = Path(str(prefix) + '.result.json')
    if receipt.exists():
        d = json.loads(receipt.read_text())
        if d.get('Passed') and sha(R / d['Path']) == d['SHA256']:
            print(json.dumps(d)); return
    E = module('gram_exact', 'exact-recursive-q4.py')
    Q = E.Q
    FF = module('gram_field', 'finite_field.py')
    from flint import nmod_mat
    zero = (E.fmpq(0),)*4
    one = (E.fmpq(1),) + zero[1:]
    imag = (zero[0], zero[1], one[0], zero[3])
    def parse(z): return tuple(E.fmpq(x) for x in z)
    if grade == [3, 1, 2]:
        hp = 'canonical-entry-hermitian-pilot.json'
        hrp = 'canonical-entry-hermitian-pilot-result.json'
        wp = 'high-weight-ward-column-pilot.json'
        wrp = 'high-weight-ward-column-pilot-result.json'
    else:
        hp = 'hermitian-entry-maps/' + tag + '.json'
        hrp = 'hermitian-entry-maps/' + tag + '.result.json'
        wp = 'high-weight-ward-columns/' + tag + '.json'
        wrp = 'high-weight-ward-columns/' + tag + '-result.json'
    hr = read(hrp)
    assert hr['Passed'] and sha(R / hp) == hr['OutputSHA256']
    h = read(hp)
    assert h['Grade'] == grade and h['ExactAdjointClosure']
    assert sha(R / h['SourceMap']) == h['SourceMapSHA256']
    raw = read(h['SourceMap'])
    assert raw['Passed'] and raw['Grade'] == grade
    wr = read(wrp)
    assert wr['Passed'] and sha(R / wp) == wr['OutputSHA256']
    ward = read(wp)
    assert ward['HermitianMapSHA256'] == hr['OutputSHA256']
    cp = read('complete-contact-grading-audit-result.json')
    assert cp['Passed'] and cp['EveryContractionRaisesWeightExactly'] == 6
    assert sha(R/'complete-contact-grading-audit.json') == cp['OutputSHA256']
    plan = read('gram-contraction-plan.json')
    blocks = {b['ID']:(i, b) for i,b in enumerate(plan['Blocks'])}
    pos = {bid:{(x['SectorID'],x['SectorRow']):i for i,x in enumerate(b['Rows'])}
           for bid,(_,b) in blocks.items()}
    locations = []
    for e in raw['Entries']:
        bi, b = blocks[e['Block']]
        i = pos[e['Block']][e['LeftSectorID'],e['LeftSectorRow']]
        j = pos[e['Block']][e['RightSectorID'],e['RightSectorRow']]
        locations.append((bi,i,j))
    expected = {(bi,i,j) for bi,b in enumerate(plan['Blocks'])
                for i,a in enumerate(b['Rows']) for j,c in enumerate(b['Rows'])
                if [x+y for x,y in zip(a['Grade'],c['Grade'])] == grade}
    assert len(set(locations)) == len(locations) and set(locations) == expected
    m = h['Moments']; n = len(locations); reverse = h['ReverseEntryIndices']
    assert len(h['Recipe']) == len(raw['CoefficientRows']) == len(ward['Columns']) == m
    assert all(locations[reverse[k]] == (b,j,i) for k,(b,i,j) in enumerate(locations))
    nullreceipt = read('ward-nullspace-complete-result.json')
    assert nullreceipt['Passed'] and sha(R/'ward-nullspace-complete-maps.json') == nullreceipt['OutputSHA256']
    null = read('ward-nullspace-complete-maps.json')
    rowid = {(x['Block'],x['GramRow'],x['NullPivotRow']):i for i,x in enumerate(ward['Rows'])}
    links = {}
    for block in null['Blocks']:
        bi = blocks[block['Block']][0]
        for p,j,z in block['RREFEntries']:
            v = Q.conj(parse(z))
            for i in range(block['OriginalOrder']):
                links.setdefault((bi,i,j),[]).append((rowid[block['Block'],i,p], v))
    prime = 1000033; field = FF.QuadraticField(prime)
    def embed(z):
        assert all(int(x.denominator)%prime for x in z)
        v = Q.embed(z, field)
        assert v[1] == 0
        return v[0]
    probes = []
    cache = {}
    for bi,i,j in locations:
        if bi not in cache:
            rr = read('leading-integer-gram-completed/%03d.json' % bi)
            assert rr['Passed'] and rr['Prime'] == prime and rr['PointSeed'] == 2026112900
            assert sha(R/rr['Path']) == rr['OutputSHA256']
            d = read(rr['Path']); assert d['Rows'] == plan['Blocks'][bi]['Rows']
            cache[bi] = d['Values']
        probes.append(cache[bi][i][j])
    del cache
    image = nmod_mat(n,m,prime)
    outpath = Path(str(prefix) + '.jsonl.gz')
    tmp = outpath.with_name(outpath.name + '.%d.tmp' % os.getpid())
    nnz = 0
    with gzip.open(str(tmp), 'wt', compresslevel=3) as f:
        header = dict(Type='header',Grade=grade,RealMoments=m,Locations=locations,
                      HermitianMap=hp,HermitianMapSHA256=hr['OutputSHA256'],
                      SourceMap=h['SourceMap'],SourceMapSHA256=h['SourceMapSHA256'],
                      WardColumns=wp,WardColumnsSHA256=wr['OutputSHA256'],
                      HighWeightContactsExactlyZero=True)
        f.write(json.dumps(header,separators=(',',':'))+'\n')
        for k, recipe in enumerate(h['Recipe']):
            row = [parse(z) for z in raw['CoefficientRows'][recipe['OriginalColumn']]]
            phase = one if recipe['Phase'] == 0 else imag
            values = [Q.mul(phase,Q.add(row[i],Q.scale(Q.conj(row[reverse[i]]),recipe['AdjointSign']))) for i in range(n)]
            assert all(values[reverse[i]] == Q.conj(values[i]) for i in range(n))
            entries = []; wcol = {}
            for i,z in enumerate(values):
                if not any(z): continue
                image[i,k] = embed(z)
                entries.append([i,[str(x) for x in z]])
                for eq,v in links.get(locations[i],[]):
                    wcol[eq] = Q.add(wcol.get(eq,zero),Q.mul(z,v))
            wcol = {i:z for i,z in wcol.items() if any(z)}
            assert wcol == {eq:parse(z) for eq,z in ward['Columns'][k]}, ('exact Ward mismatch',grade,k)
            nnz += len(entries)
            f.write(json.dumps(dict(Type='column',Column=k,Entries=entries),separators=(',',':'))+'\n')
            if k%10 == 0: progress('exporting-exact-Hermitian-Gram',ColumnsDone=k+1,Columns=m,Nonzeros=nnz)
    chosen = h['ChosenEntryIndices']
    square = nmod_mat([[int(image[i,j]) for j in range(m)] for i in chosen],prime)
    assert square.det() != 0
    solution = square.solve(nmod_mat([probes[i] for i in chosen],prime))
    assert image*solution == nmod_mat(probes,prime), 'independent original-entry replay'
    tmp.replace(outpath)
    result = dict(Passed=True,Grade=grade,RealMoments=m,OriginalEntries=n,
                  ExactHermitianCoefficientChecks=m*n,ExactWardColumnsMatched=m,
                  IndependentOriginalEntriesReplayed=n,NonzeroCoefficients=nnz,
                  Path=str(outpath.relative_to(R)),SHA256=sha(outpath),
                  SourceSHA256=cfg['Sources']['full-gram-grade-20261130.py'],
                  Seconds=time.monotonic()-start,NewTensorEvaluations=0,SDPStarted=False)
    save('.result.json',result); progress('finished',Passed=True); print(json.dumps(result))

try:
    main()
except Exception:
    save('.result.json',dict(Passed=False,Grade=grade,Error=traceback.format_exc(),Seconds=time.monotonic()-start))
    raise
