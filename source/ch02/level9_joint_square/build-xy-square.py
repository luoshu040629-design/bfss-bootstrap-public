"""A joint 3x3 moment lift for (1,x2,K), with proved interval outer bounds."""
import hashlib,importlib.util,json,os,shutil,time
from decimal import Decimal as D,ROUND_CEILING,ROUND_FLOOR,getcontext
from fractions import Fraction as Q
from pathlib import Path
BASE=Path(__file__).resolve().parent;getcontext().prec=100;SOURCE=BASE.parent/(BASE.name+'-tight1');ROOT=BASE.parent/(BASE.name+'-xy-square');assert not ROOT.exists()
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,d):Path(p).write_text(json.dumps(d,indent=2))
spec=importlib.util.spec_from_file_location('assemble',BASE/'joint-assemble.py');A=importlib.util.module_from_spec(spec);spec.loader.exec_module(A)
proofs=[];bounds=[]
for tag,direction in [('k-lower','lower'),('k-upper','upper')]:
    p=BASE.parent/(BASE.name+'-'+tag)/'solves/xmin-extrapolated/validated-result.json';d=read(p);assert d['Passed'] and d['KBoundDirection']==direction;bounds.append(D(d['KBound']));proofs.append(dict(Path=str(p),SHA256=sha(p),NumericalKBound=d['KBound'],Direction=direction))
margin=D('0.000001');grid=D('0.0000001');kl=Q(((bounds[0]-margin)/grid).to_integral_value(rounding=ROUND_FLOOR)*grid);ku=Q(((bounds[1]+margin)/grid).to_integral_value(rounding=ROUND_CEILING)*grid);assert 0<kl<ku;ROOT.mkdir()
for name in ['lifted','exact','model','logs','workers','solves']:(ROOT/name).mkdir()
for name in ['assembly-common.wl','export-common.wl','exact-radical-export.wl','admitted-math.py','native-psd-certificate.wl','point-config.json','point_config.py','modular-exact.py','reduced-sdpb.py','native9_phase_fold.py','joint-assemble.py','joint-model.py','joint-seed.py','joint-solve.py','joint-audit.py','joint-audit-psd.wls','joint-extrapolate.py']:shutil.copy2(BASE/name,ROOT/name)
(ROOT/'poly').symlink_to(BASE/'poly',target_is_directory=True)
lift=read(SOURCE/'lifted/result.json');cm=read(SOURCE/'lifted/coordinate-map.json');t=cm['Columns']+1;cm.update(Columns=t,ExtraSquareCoordinate=t,ExtraSquareExpression='K^2');dump(ROOT/'lifted/coordinate-map.json',cm)
for name in ['equations.jsonl','objective-x.json','objective-K.json','field-inventory.json','product-equations.jsonl','fixed-specialization-comparison.json']:(ROOT/'lifted'/name).symlink_to(SOURCE/'lifted'/name)
for name in ['native-map.jsonl','rational-map.jsonl','zero-map.jsonl']:(ROOT/'exact'/name).symlink_to(BASE/'exact'/name)
manifest=read(BASE/'exact/manifest.json');manifest['OriginalFreeCoordinateIndices'].append(t);manifest['FreeVariables']+=1;manifest['IndependentFreeSquareVariableAdded']=t;dump(ROOT/'exact/manifest.json',manifest)
gauge=read(BASE/'exact/gauge.json');gauge['VariableWeightMasks'].append([t,0]);gauge['IndependentFreeSquareVariableAdded']=t;dump(ROOT/'exact/gauge.json',gauge)
gate=read(BASE/'exact/gate.json');gate.update(FreeVariables=manifest['FreeVariables'],ExactFreeVariableExtension=t,ParentGateSHA256=sha(BASE/'exact/gate.json'),ExtensionProof='the new K-square coordinate occurs in no affine equality; every original map coefficient is unchanged');dump(ROOT/'exact/gate.json',gate)
cones=[]
for rank,c in enumerate(lift['Cones']):
    target=ROOT/'lifted'/Path(c['Path']).name;os.link(c['Path'],str(target));new=dict(c,Path=str(target));cones.append(new);old=SOURCE/'model'/('block-{:03d}-result.json'.format(rank));report=read(old);assert sha(report['Path'])==report['SHA256'];reduced=ROOT/'model'/('block-{:03d}.jsonl'.format(rank));os.link(report['Path'],str(reduced));report.update(Path=str(reduced),ExactGateSHA256=sha(ROOT/'exact/gate.json'),ReusedExactReductionSHA256=sha(old),BasisExtensionProof='new free K-square variable is absent from this cone and every reused coordinate-map term');dump(ROOT/'model'/old.name,report)
x,s=cm['X'],cm['Square'];X={x:{1:Q(1)}};S={s:{1:Q(1)}};T={t:{1:Q(1)}};ONE={0:{1:Q(1)}};K=A.field(read(SOURCE/'lifted/objective-K.json'));index=dict(cm['OriginalToCompact']);products={index[original]:product for original,product in cm['Products']};products.update({0:x,x:s});assert set(K)<=set(products);W={products[j]:v for j,v in K.items()};xl,xu=[Q(*a) for a in lift['X2Interval']]
def scale(row,q):return {j:{d:v*q for d,v in a.items()} for j,a in row.items() if q}
def combine(*items):
    row={}
    for q,v in items:row=A.addrow(row,v,q)
    return row
def addcone(name,n,entries,kind):
    path=ROOT/'lifted'/(name+'.jsonl');header=dict(Kind=kind,Dimension=n,KInterval=[[kl.numerator,kl.denominator],[ku.numerator,ku.denominator]],X2Interval=lift['X2Interval'])
    with path.open('w') as f:
        A.line(f,header)
        for (i,j),row in sorted(entries.items()):
            if row:A.line(f,dict(I=i,J=j,**A.enc(row)))
    cones.append(dict(Path=str(path),SHA256=sha(path),**header))
addcone('joint-x-K-square',3,{(1,1):ONE,(1,2):X,(1,3):K,(2,2):S,(2,3):W,(3,3):T},'joint-x-K-square')
addcone('K-square-secant',1,{(1,1):combine((kl+ku,K),(-1,T),(-kl*ku,ONE))},'K-square-secant')
addcone('K-lower',1,{(1,1):combine((1,K),(-kl,ONE))},'K-interval')
addcone('K-upper',1,{(1,1):combine((-1,K),(ku,ONE))},'K-interval')
facets=[combine((1,W),(-xl,K),(-kl,X),(xl*kl,ONE)),combine((1,W),(-xu,K),(-ku,X),(xu*ku,ONE)),combine((-1,W),(xu,K),(kl,X),(-xu*kl,ONE)),combine((-1,W),(xl,K),(ku,X),(-xl*ku,ONE))]
for i,row in enumerate(facets):addcone('x-K-McCormick-{}'.format(i+1),1,{(1,1):row},'x-K-product-envelope')
lift.update(Cones=cones,Columns=t,ExtraSquareCoordinate=t,JointMomentMatrix='[[1,x2,K],[x2,s,uK],[K,uK,tK]]',KInterval=[[kl.numerator,kl.denominator],[ku.numerator,ku.denominator]],KBoundProofs=proofs,KBoundSafetyMargin=str(margin),ExactFreeVariableExtension=True,OriginalAffineEqualityBytesUnchanged=True,AdditionalConeRanks=list(range(33,len(cones))));dump(ROOT/'lifted/result.json',lift)
config=read(SOURCE/'joint-config.json');config.update(ObjectiveType='xmin',KInterval=lift['KInterval'],JointX2KSquareMatrix=True,McCormickProductEnvelopes=True);dump(ROOT/'joint-config.json',config);dump(ROOT/'submission.json',read(BASE/'refinements/xy-square-submission.json'));print(json.dumps(dict(Passed=True,Root=str(ROOT),KInterval=[str(D(kl.numerator)/D(kl.denominator)),str(D(ku.numerator)/D(ku.denominator))],FreeVariables=manifest['FreeVariables'],Cones=len(cones),OriginalExactEliminationReused=True)))
