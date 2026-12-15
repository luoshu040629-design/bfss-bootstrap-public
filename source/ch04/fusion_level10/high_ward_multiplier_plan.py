"""Spanning-source plan from the frozen PBW rows and exact character counts.

This does not materialize multiplier polynomials or new physical SDP rows.
The P^4 psi obstruction is handled by reusing the complete X^4 covariant
space with X renamed P, solely as an auxiliary multiplier source.
"""
import argparse, hashlib, itertools, json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from ward_scope import weight

ZERO=(0,0,0,0)
SPINOR=(0,0,0,1)

def spinor_tensor(spin):
    """B4 minuscule rule: retain dominant lambda+nu for the 16 weights nu."""
    a,b,c,d=spin
    lam=(2*(a+b+c)+d,2*(b+c)+d,2*c+d,d)
    out=set()
    for nu in itertools.product((-1,1),repeat=4):
        z=tuple(x+y for x,y in zip(lam,nu))
        if z[0]>=z[1]>=z[2]>=z[3]>=0:
            assert all((z[i]-z[i+1])%2==0 for i in range(3))
            out.add(((z[0]-z[1])//2,(z[1]-z[2])//2,(z[2]-z[3])//2,z[3]))
    return out

def spin_dimension(spin):
    a,b,c,d=spin
    lam=(2*(a+b+c)+d,2*(b+c)+d,2*c+d,d)
    rho=(7,5,3,1);z=[a+b for a,b in zip(lam,rho)];dim=Fraction(1)
    for i in range(4):
        dim*=Fraction(z[i],rho[i])
        for j in range(i+1,4):dim*=Fraction(z[i]**2-z[j]**2,rho[i]**2-rho[j]**2)
    assert dim.denominator==1
    return int(dim)

def channels(left,right,generator_input=True):
    out=[]
    by=defaultdict(list)
    for r in right:by[tuple(r['Color']),tuple(r['Spin'])].append(r)
    for l in left:
        for spin in sorted(spinor_tensor(l['Spin'])):
            color=tuple(l['Color']) if generator_input else tuple(reversed(l['Color']))
            for r in by[color,spin]:
                out.append(dict(LeftSector=l['ID'],RightSector=r['ID'],
                    LeftGrade=l['Grade'],RightGrade=r['Grade'],
                    LeftColor=l['Color'],RightColor=r['Color'],
                    LeftSpin=l['Spin'],RightSpin=r['Spin'],
                    LeftRows=l['ExpectedRows'],RightRows=r['ExpectedRows'],
                    SourceRows=l['ExpectedRows']*r['ExpectedRows'],
                    LeftDagger=generator_input))
    return out

def compile_plan(manifest,inventory,moments,generator_input=True):
    by=defaultdict(list)
    for t in manifest['Sectors']:
        assert weight(t['Grade'])<=10
        by[tuple(t['Grade'])].append(t)
    by[0,0,0].append(dict(ID='vacuum',Grade=[0,0,0],Color=[0,0],Spin=list(ZERO),ExpectedRows=1))
    spins={tuple(t['Spin']) for rows in by.values() for t in rows}
    for s in spins:
        assert sum(spin_dimension(t) for t in spinor_tensor(s))==16*spin_dimension(s)
    records=[];total=expected=0
    for rec in inventory['Records']:
        if rec['Family']!='QBracket' or not rec['MultiplierMultiplicity']:continue
        grade=rec['MultiplierGrade'];options=[]
        for left in by:
            right=tuple(a-b for a,b in zip(grade,left))
            if min(right)<0 or right not in by:continue
            cs=channels(by[left],by[right],generator_input);count=sum(c['SourceRows'] for c in cs)
            options.append((count,left,right,cs))
        if options:
            count,left,right,cs=min(options,key=lambda o:(o[0],o[1],o[2]))
            route='complete-two-row-PBW-product'
        else:
            assert grade==[0,4,1],('Uncovered source grade',grade)
            cs=channels(by[4,0,0],by[0,0,1],generator_input);count=sum(c['SourceRows'] for c in cs)
            left,right=(0,4,0),(0,0,1);route='X4-covariants-renamed-to-P4'
            for c in cs:c['LeftSpeciesRelabel']={'X':'P'}
        assert count>=rec['MultiplierMultiplicity'],('Insufficient fusion channels',grade,count,rec)
        records.append(dict(Family='QBracket',MultiplierGrade=grade,
            CharacterMultiplicity=rec['MultiplierMultiplicity'],SpanningSourceRows=count,
            Route=route,EffectiveLeftGrade=list(left),EffectiveRightGrade=list(right),Channels=cs))
        total+=count;expected+=rec['MultiplierMultiplicity']
    moment_by={tuple(t['Grade']):t for t in moments['Cases']}
    hrecords=[]
    for rec in inventory['Records']:
        if rec['Family']!='HBracket' or not rec['MultiplierMultiplicity']:continue
        grade=tuple(rec['MultiplierGrade']);m=moment_by[grade]
        assert m['IndependentSingletMoments']==rec['MultiplierMultiplicity']
        hrecords.append(dict(Family='HBracket',MultiplierGrade=list(grade),
            SourceRows=m['IndependentSingletMoments'],Route='existing-selected-scalar-moment-basis',
            MomentBasisPath=m['Path'],MomentBasisSHA256=m['SHA256'],SelectedSplit=m['SelectedSplit']))
    vertices={}
    for rec in records:
        for c in rec['Channels']:
            specs=([('spin',c['RightSpin'],list(SPINOR),c['LeftSpin'])] if generator_input else
                   [('color',c['LeftColor'],c['RightColor'],[0,0]),
                    ('spin',c['LeftSpin'],c['RightSpin'],list(SPINOR))])
            for group,a,b,target in specs:
                zero=[0]*len(a)
                if a==zero or b==zero:continue
                key=(group,tuple(a),tuple(b),tuple(target))
                vertices[key]=dict(Group=group,A=a,B=b,C=target,Multiplicity=1)
    return dict(Schema='SU3-high-Ward-multiplier-spanning-plan-v2',Passed=True,
        QCharacterMultiplicity=expected,QSpanningSourceRows=total,
        HScalarSourceRows=sum(r['SourceRows'] for r in hrecords),
        QRecords=records,HRecords=hrecords,RequiredVertices=list(vertices.values()),
        SpinorTensorDimensionRegressions=len(spins),
        SpanningArgument='surjective species-wise PBW multiplication and exact compact-group invariant projection; X4 and P4 are identical symmetric representations',
        SourceProduct=('left physical adjoint times right ordinary Weyl symbol; CG(right x Q -> left) and stored positive component metric'
                       if generator_input else 'ordinary Weyl symbol, with explicit exterior fermion sign'),
        GeneratorInputOrientation=generator_input,
        StoredHermitianComponentMetricRequired=generator_input,
        FrozenPBWCompletenessIsAnInputHypothesis=True,
        GramRowsAdded=False,MultiplierPolynomialsMaterialized=False,
        WardEquationsGenerated=False,DomainAdmissionPending=True,SDPStarted=False)

def main():
    p=argparse.ArgumentParser();p.add_argument('--manifest',required=True);p.add_argument('--inventory',required=True)
    p.add_argument('--moments',required=True);p.add_argument('--output',required=True)
    p.add_argument('--scalar-target',action='store_true');a=p.parse_args()
    paths={k:Path(getattr(a,k)) for k in ('manifest','inventory','moments')}
    docs={k:json.loads(v.read_text(encoding='utf-8-sig')) for k,v in paths.items()}
    inventory=docs['inventory'].get('Inventory',docs['inventory'])
    out=compile_plan(docs['manifest'],inventory,docs['moments'],not a.scalar_target)
    out['InputHashes']={k:dict(Path=str(v.resolve()),SHA256=hashlib.sha256(v.read_bytes()).hexdigest()) for k,v in paths.items()}
    output=Path(a.output)
    if output.exists():raise FileExistsError('Refusing to overwrite an existing spanning plan')
    output.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in out.items() if k not in ('QRecords','HRecords','RequiredVertices','InputHashes')},indent=2))
    print('RequiredVertices:',len(out['RequiredVertices']))

if __name__=='__main__':main()
