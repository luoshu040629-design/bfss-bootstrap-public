"""Read exact Gram halves with their individual quantum-contact scopes.

The two halves can contain grades absent from their Ward sum.  They cancel
only after both halves have been added; checking the sum's scope on one
half is incorrect.  The original full-Ward scope check remains unchanged.
"""
import gzip,hashlib,json
from fractions import Fraction
try:from .high_ward_gram_scope import star_product_grades
except ImportError:from high_ward_gram_scope import star_product_grades


def gram_halves(engine,left,right,maps):
    Q=engine.Q
    def block(s):return next(i for i,b in enumerate(engine.blocks) if b['Color']==s['Color'] and b['Spin']==s['Spin'])
    ab,bb=block(left),block(right)
    assert ab!=bb,'Opposite spin parity must be in distinct Gram packets'
    def locate(b,s,i):return next(j for j,r in enumerate(engine.blocks[b]['Rows']) if r['SectorID']==s['ID'] and r['SectorRow']==i)
    ai=[locate(ab,left,i) for i in range(left['ExpectedRows'])];bi=[locate(bb,right,i) for i in range(right['ExpectedRows'])]
    li=[locate(bb,s,i) for s,i in maps['LeftTargets']];ri=[locate(ab,s,i) for s,i in maps['RightTargets']]
    wanted={ab:{(a,r) for a in ai for r in ri},bb:{(l,b) for l in li for b in bi}}
    root=engine.root;index=json.loads((root/'full-generation-20261130/contact-repair-v2/original-Gram-packets/index.json').read_text())
    assert index['Passed'] and index['AllSourceRecordsReplayed'];values={};proofs=[]
    for b,locations in wanted.items():
        if not locations:continue
        artifact=next(r for r in index['Artifacts'] if r['BlockIndex']==b);path=root/artifact['Path']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==artifact['SHA256']
        for ij in locations:values[b,ij]={}
        with gzip.open(path,'rt') as stream:
            assert json.loads(next(stream))['BlockIndex']==b
            for line in stream:
                record=json.loads(line)
                for i,j,c in record['Entries']:
                    if (i,j) in locations:values[b,(i,j)][record['Coordinate']]=Q.parse(c)
        proofs.append(dict(Block=b,Path=str(path),SHA256=artifact['SHA256']))
    hs=engine.sym.sector(right['ID'])['OutputComponentMetricFactors']['Spin']
    lf=Fraction(engine.blocks[bb]['RepresentationDimension'],hs[maps['Beta']]);rf=Fraction(engine.blocks[ab]['RepresentationDimension'])
    if maps.get('ComponentWard'):
        ah=engine.sym.sector(left['ID'])['OutputComponentMetricFactors']['Spin']
        lf=Fraction(1,hs[maps['Beta']]);rf=Fraction(1,ah[maps['LeftComponent']])
    lhs=[];rhs=[]
    def accumulate(out,coefficient,entries,factor):
        if not any(coefficient):return
        for j,q in entries.items():
            v=Q.add(out.get(j,Q.ZERO),Q.scale(Q.mul(coefficient,q),factor))
            if any(v):out[j]=v
            else:out.pop(j,None)
    for i,a in enumerate(ai):
        for j,b in enumerate(bi):
            l={};r={}
            for k,c in enumerate(maps['Left'][i]):accumulate(l,c,values[bb,(li[k],b)],lf)
            for k,c in enumerate(maps['Right'][j]):accumulate(r,c,values[ab,(a,ri[k])],rf)
            lhs.append(l);rhs.append(r)
    chart=json.loads((root/'full-generation-20261130/contact-repair-v2/assembled-gram-ward-index.json').read_text())
    grades={c['CoordinateOffset']+i:tuple(c['Grade']) for c in chart['Cases'] for i in range(c['RealMoments'])}
    left_scope=set().union(*(star_product_grades(s['Grade'],right['Grade']) for s,i in maps['LeftTargets'])) if maps['LeftTargets'] else set()
    right_scope=set().union(*(star_product_grades(left['Grade'],s['Grade']) for s,i in maps['RightTargets'])) if maps['RightTargets'] else set()
    assert all(grades[j] in left_scope for row in lhs for j in row),'Left Gram-half contact outside its star product'
    assert all(grades[j] in right_scope for row in rhs for j in row),'Right Gram-half contact outside its star product'
    return lhs,rhs,dict(PacketProofs=proofs,LeftTraceFactor=str(lf),RightTraceFactor=str(rf),
        HalfTermQuantumContactsIncluded=True,IndividualHalfScopeChecked=True,
        FullWardContactCancellationRequiresBothHalves=True)
