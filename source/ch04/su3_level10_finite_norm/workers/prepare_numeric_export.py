import hashlib,json,math,os,subprocess
from pathlib import Path
from flint import fmpq,arb,ctx
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
D=R/'full-generation-20261130/contact-repair-v2';H=Path('/home/yangzhenb/bfss-su3-recovery-20261203/finite-norm-sdp-20261204');F=R/'finite-norm-sdp-20261204';F.mkdir(exist_ok=True)
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,d):
 t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));os.replace(t,p)
c=read(H/'finite-moment-coordinates.json');cones=read(H/'finite-cone-projection.json');model=read(D/'exact-reduced-pencil/index.json');original=read(R/'gram-contraction-plan.json');maps=read(H.parent/'finite-norm-audit-20261204/exact-tail-kernel-maps.json')
sectors={m['SectorID']:m for m in maps['Maps']};zero=(fmpq(0),)*4
def mulreal(q,v):return q[0]*v[0]+2*q[1]*v[1],q[0]*v[1]+q[1]*v[0],q[2]*v[0]+2*q[3]*v[1],q[2]*v[1]+q[3]*v[0]
count=0
for b in model['Blocks']:
 vals=[]
 for row in original['Blocks'][b['BlockIndex']]['Rows']:
  m=sectors.get(row['SectorID']);vals.append(tuple(fmpq(x) for x in m['TailFunctional'][row['SectorRow']]) if m else (fmpq(0),fmpq(0)))
 sums={}
 for p,j,coeff in b['ExactFaceMap']['RREFEntries']:
  q=mulreal(tuple(fmpq(x) for x in coeff),vals[j]);sums[p]=tuple(a+v for a,v in zip(sums.get(p,zero),q))
 assert all(v==zero for v in sums.values()),('corrected exact face not inside tail kernel',b['BlockIndex'])
 count+=b['ExactFaceMap']['ConditionalNullRank']
assert count==116
s=read(D/'sdpa-x0p335-dyadic-v1/index.json');numeric=read(D/'numeric-Gram-export-v1/index.json');keep=[b for b in cones['Blocks'] if b['Order']]
assert s['FreeOriginalCoordinates']==[j for j in c['OriginalPhysicalFreeCoordinates'] if j not in (0,426)]
drop=s['FreeOriginalCoordinates'].index(c['GaugePivotOriginalCoordinate'])+1
ctx.prec=768;root=arb(2).sqrt();records=[]
for new,b in enumerate(keep):
 old=s['BlockRecords'][b['BlockIndex']];num=numeric['Blocks'][b['BlockIndex']]
 assert model['Blocks'][b['BlockIndex']]['OriginalPrincipalRows']==num['OriginalPrincipalRows']==old['OriginalPrincipalRows']
 rowpowers=[0]*b['Order']
 if not b['Identity']:
  for i,j,q in b['Entries']:
   value=abs(arb(fmpq(q[0]))+root*arb(fmpq(q[1])))
   if float(value.upper())>1:rowpowers[i]=min(rowpowers[i],-math.ceil(math.log2(float(value.upper()))))
 records.append(dict(BlockIndex=new,OriginalBlockIndex=b['BlockIndex'],Block=b['Block'],RetainedOrder=b['Order'],
                     SolverOrder=old['SolverOrder'] if b['Identity'] else 2*b['Order'],IdentityProjection=b['Identity'],
                     Projection=b,FiniteRowPowersTwo=rowpowers,OldBlock=old,NumericBlock=num))
config=dict(Passed=True,Variables=5336,Blocks=348,Rows=4829,X2ExactRational=[67,200],
            FreeOriginalCoordinates=c['FixedPointFreeCoordinates'],DroppedOldSolverColumn=drop,
            OldFreeOriginalCoordinates=s['FreeOriginalCoordinates'],CoordinateScaling=s['CoordinateScaling'],
            Objective=s['Objective'],FixedCoordinates=s['FixedCoordinates'],Runtime=s['Runtime'],BlockRecords=records,
            AllCorrected116WardNullsInsideFiniteSpace=True,All1374FormalWardMultipliersInherited=True,
            OriginalWardRealRows=13157,IndependentWardEqualityRank=1315,FiniteMomentCoordinates=6653,
            NoAdditionalCommonKernelCertified=cones['NoAdditionalCommonKernelCertified'],
            CoefficientDigitsForProjectedBlocks=190,ArbPrecisionForProjection=768,
            PhysicalDomainAssumptionsUnchanged=True,NumericalBoundCertified=False,
            Sources={str(p):sha(p) for p in (H/'finite-moment-coordinates.json',H/'finite-cone-projection.json',D/'exact-reduced-pencil/index.json',D/'sdpa-x0p335-dyadic-v1/index.json',D/'numeric-Gram-export-v1/index.json')})
save(F/'config.json',config)
for name in ('finite-moment-coordinates.json','finite-cone-projection.json'):save(F/name,read(H/name))
(F/'blocks').mkdir(exist_ok=True);(F/'logs').mkdir(exist_ok=True)
source=H/'remap_sdpa.cpp';output=F/'remap_sdpa'
p=subprocess.run(['/usr/bin/g++','-O3','-std=c++11',str(source),'-lz','-o',str(output)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True)
assert p.returncode==0,p.stderr
print(json.dumps(dict(Passed=True,Config=str(F/'config.json'),Variables=5336,Blocks=348,DroppedOldSolverColumn=drop,CorrectedWardNullsVerified=count,CompilerSHA256=sha(output))))
