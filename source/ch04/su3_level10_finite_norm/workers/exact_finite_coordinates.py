"""Recover the unique discarded moment direction and preserve all Ward forms.

Runs on one non-gnall compute node. Scientific source files are read-only;
artifacts are framed on stdout for the writable HOME login-side collector.
"""
import base64,gzip,hashlib,json,random,re,socket,time
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from flint import fmpq,fmpq_mat,nmod_mat
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
D=R/'full-generation-20261130/contact-repair-v2';H=Path('/home/yangzhenb/bfss-su3-recovery-20261203')
started=time.monotonic();Z=(fmpq(0),fmpq(0));ONE=(fmpq(1),fmpq(0));prime=1000033
def read(p):return json.loads(p.read_text())
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for z in iter(lambda:f.read(1048576),b''):h.update(z)
 return h.hexdigest()
def log(s,**kw):print(json.dumps(dict(Stage=s,Seconds=time.monotonic()-started,**kw)),flush=True)
def artifact(name,d):
 raw=json.dumps(d,separators=(',',':')).encode();print(json.dumps(dict(Type='artifact',Name=name,SHA256=hashlib.sha256(raw).hexdigest(),Data=base64.b64encode(gzip.compress(raw,3)).decode())),flush=True)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def mul(a,b):
 if a==Z or b==Z:return Z
 if b==ONE:return a
 return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def inv(a):
 d=a[0]*a[0]-2*a[1]*a[1];assert d
 return a[0]/d,-a[1]/d
def ser(a):return [str(x) for x in a]
@lru_cache(300000)
def parse(q):return tuple(fmpq(x) for x in q)
@lru_cache(300000)
def rational_mod(q):
 x=fmpq(q);return int(x.numerator)%prime*pow(int(x.denominator)%prime,prime-2,prime)%prime
root=next(i for i in range(2,prime) if i*i%prime==2)
imag=next(i for i in range(2,prime) if i*i%prime==prime-1)
def mod(q):return (rational_mod(str(q[0]))+root*rational_mod(str(q[1])))%prime
maps=read(H/'finite-norm-audit-20261204/exact-tail-kernel-maps.json');validated=read(H/'finite-norm-audit-20261204/tail-kernel-validation.json')
assert sha(H/'finite-norm-audit-20261204/exact-tail-kernel-maps.json')==validated['TailKernelMapsSHA256']
gp=read(R/'gram-contraction-plan.json');sectors={m['SectorID']:m for m in maps['Maps']}
index=read(D/'assembled-gram-ward-index.json');case=next(c for c in index['Cases'] if c['Grade']==[10,0,0]);assert case['RealMoments']==53 and case['CoordinateOffset']==6601
path=R/case['Path'];assert sha(path)==case['SHA256']
rowmaps={};removed={}
for bi,b in enumerate(gp['Blocks']):
 m=next((sectors[r['SectorID']] for r in b['Rows'] if r['SectorID'] in sectors),None)
 if m:
  pivot=next(i for i,r in enumerate(b['Rows']) if r['SectorID']==m['SectorID'] and r['SectorRow']==m['PivotRowOneBased']-1)
  removed[bi]=pivot
 else:pivot=None
 free=[i for i in range(b['Order']) if i!=pivot];fi={i:j for j,i in enumerate(free)}
 reverse=defaultdict(list)
 for old in free:
  reverse[old].append((fi[old],ONE));r=b['Rows'][old]
  if m and r['SectorID']==m['SectorID']:
   q=neg(parse(tuple(m['TailFunctional'][r['SectorRow']])))
   if q!=Z:reverse[pivot].append((fi[old],q))
 rowmaps[bi]=reverse
forms={};allcols={}
with gzip.open(path,'rt') as f:
 head=json.loads(next(f));locations=head['Locations'];assert len(locations)==7852
 for line in f:
  record=json.loads(line);col=record['Column'];out=allcols.setdefault(col,{})
  for loc,coeff in record['Entries']:
   bi,i,j=locations[loc];q=parse(tuple(coeff));assert len(q)==4
   for ni,a in rowmaps[bi][i]:
    for nj,b in rowmaps[bi][j]:
     factor=mul(a,b)
     for part in range(2):
      value=mul(q[2*part:2*part+2],factor)
      if value==Z:continue
      key=(bi,ni,nj,part);out[key]=add(out.get(key,Z),value)
assert set(allcols)==set(range(53))
for col,out in allcols.items():
 for (bi,i,j,part),q in out.items():
  assert out.get((bi,j,i,part),Z)==(q if part==0 else neg(q)),('projected Hermiticity',col,bi,i,j,part)
  if i<=j and q!=Z:forms.setdefault((bi,i,j,part),{})[col]=q
log('finite-Gram-forms-assembled',Forms=len(forms),Columns=53)
pivots={};selected=[]
for location,row in sorted(forms.items()):
 v=[mod(row.get(i,Z)) for i in range(53)]
 for p,old in sorted(pivots.items()):
  c=v[p]
  if c:v=[(a-c*b)%prime for a,b in zip(v,old)]
 p=next((i for i,a in enumerate(v) if a),None)
 if p is None:continue
 c=pow(v[p],prime-2,prime);pivots[p]=[c*a%prime for a in v];selected.append((location,row))
 if len(selected)==52:break
assert len(selected)==52,'expected exactly one discarded scalar moment direction'
free=next(i for i in range(53) if i not in pivots);cols=sorted(pivots);A=fmpq_mat(104,104);rhs=fmpq_mat(104,1)
for i,(_,row) in enumerate(selected):
 for j,c in enumerate(cols):
  a,b=row.get(c,Z);A[i,j]=a;A[i,52+j]=2*b;A[52+i,j]=b;A[52+i,52+j]=a
 a,b=row.get(free,Z);rhs[i,0]=-a;rhs[52+i,0]=-b
solution=A.solve(rhs);direction=[Z]*53;direction[free]=ONE
for j,c in enumerate(cols):direction[c]=(solution[j,0],solution[52+j,0])
assert A*solution==rhs
for location,row in forms.items():
 value=Z
 for j,q in row.items():value=add(value,mul(q,direction[j]))
 assert value==Z,('all projected finite Gram coefficients annihilate direction',location)
log('exact-moment-kernel-replayed',Rank=52,KernelDimension=1,Forms=len(forms))
physical=read(D/'global-Ward/physical-coordinates-index.json');el=read(D/'global-Ward/global-elimination-index.json');er=read(D/'global-Ward/global-elimination-result.json')
assert er['Passed'] and er['ExactRankCertified'] and sha(D/'global-Ward/global-elimination-index.json')==er['OutputSHA256']
oldfree=physical['PhysicalFreeOriginalCoordinates'];gauge=next(6601+i for i,q in enumerate(direction) if q!=Z and 6601+i in oldfree and 6601+i in el['FreeOriginalCoordinates'])
scale=inv(direction[gauge-6601]);direction=[mul(q,scale) for q in direction]
assert direction[gauge-6601]==ONE and gauge not in el['PivotOriginalCoordinates']
ward=read(D/'global-Ward/assembly-result.json');wp=R/ward['Path'];assert sha(wp)==ward['SHA256'];sums={};count=0
with gzip.open(wp,'rt') as f:
 next(f)
 for line in f:
  mt=re.search(r'"Column"\s*:\s*(\d+)',line[:120]);assert mt
  j=int(mt.group(1))
  if not 6601<=j<6654 or direction[j-6601]==Z:continue
  rec=json.loads(line);assert rec['Column']==j
  for i,q in rec['Entries']:
   sums[i]=add(sums.get(i,Z),mul(parse(tuple(q)),direction[j-6601]));count+=1
assert not any(q!=Z for q in sums.values()),'all original Ward forms admit the finite coordinates'
log('all-original-Ward-columns-exactly-replayed',Rows=ward['RealRowsAfterAuxiliaryElimination'],ActiveCoefficients=count)
# The old certified pivot minor does not use this old free coordinate.
# Column deletion therefore preserves exactly the old rank, while every
# new coordinate denotes F_j - D_j F_g, not an expectation assigned to F_g.
finitefree=[j for j in oldfree if j!=gauge];assert len(finitefree)==5338 and all(j in finitefree for j in (0,26,426))
coordinate=dict(Passed=True,Schema='SU3-L10-exact-finite-moment-coordinate-map-v1',CoefficientField='Q(sqrt(2))',
 RawOriginalCoordinates=6654,FiniteMomentCoordinates=6653,UnfixedFreeCoordinates=5338,FixedX2FreeCoordinates=5336,
 IndependentWardEqualityRank=1315,GaugePivotOriginalCoordinate=gauge,
 FiniteFormDefinition='F_j - D_j F_g; omit the identically zero form at j=g. No expectation is assigned to the divergent F_g.',
 MomentKernelDimension=1,ExactFiniteGramRank=52,FiniteGramFormsReplayed=len(forms),
 Direction=[[6601+j,ser(q)] for j,q in enumerate(direction) if q!=Z],
 OriginalPhysicalFreeCoordinates=oldfree,FinitePhysicalFreeCoordinates=finitefree,
 FixedPointFreeCoordinates=[j for j in finitefree if j not in (0,426)],
 All13157OriginalWardEquationsPreserved=True,WardCoefficientContractionsChecked=count,
 OldPivotMinorPreserved=True,OldGlobalEliminationSHA256=er['OutputSHA256'],
 OriginalWardColumnsSHA256=ward['SHA256'],OriginalX10GramSHA256=case['SHA256'],
 ExactTailKernelMapsSHA256=validated['TailKernelMapsSHA256'],PhysicalDomainAssumptionsUnchanged=True,
 SelectedRankWitnessPrime=prime,SelectedRankWitnessLocations=[list(k) for k,_ in selected],
 Seconds=time.monotonic()-started)
artifact('finite-moment-coordinates.json',coordinate)
# Native solver row projection after the already proved 116 Ward kernels.
model=read(D/'exact-reduced-pencil/index.json');cone=[]
for b in model['Blocks']:
 bi=b['BlockIndex'];orig=gp['Blocks'][bi];face=b['ExactFaceMap'];keep=face['FreeRows'];ki={k:i for i,k in enumerate(keep)}
 if bi not in removed:
  cone.append(dict(BlockIndex=bi,Block=b['Block'],OldOrder=len(keep),Order=len(keep),Identity=True));continue
 pivot=removed[bi];assert pivot in ki,('tail complement should be an old principal row',bi)
 m=next(sectors[r['SectorID']] for r in orig['Rows'] if r['SectorID'] in sectors);rows=[];entries=[]
 for old in keep:
  if old==pivot:continue
  nr=len(rows);rows.append(old);entries.append([nr,ki[old],['1','0']]);r=orig['Rows'][old]
  if r['SectorID']==m['SectorID']:
   q=neg(parse(tuple(m['TailFunctional'][r['SectorRow']])))
   if q!=Z:entries.append([nr,ki[pivot],ser(q)])
 cone.append(dict(BlockIndex=bi,Block=b['Block'],OldOrder=len(keep),Order=len(rows),Identity=False,
                  OldPrincipalRows=keep,SelectedOriginalRows=rows,Entries=entries))
assert sum(b['Order'] for b in cone)==4829 and sum(b['Order']>0 for b in cone)==348
# Reuse the old exact common-kernel modular witness, then project its values.
kr=read(D/'global-Ward/common-kernel/result.json');witness=R/kr['WitnessPath'];assert sha(witness)==kr['WitnessSHA256']
with gzip.open(witness,'rt') as f:wit=json.load(f)
assert wit['Prime']==prime and wit['RealSqrt2']==root
checks=[]
for b,values in zip(cone,wit['Blocks']):
 assert b['BlockIndex']==values['BlockIndex'];n=b['OldOrder'];r=b['Order'];samples=values['RetainedValues']
 if b['Identity']:C=nmod_mat([[int(i==j) for j in range(n)] for i in range(r)],prime)
 else:
  C=nmod_mat(r,n,prime)
  for i,j,q in b['Entries']:C[i,j]=mod(parse(tuple(q)))
 stack=[]
 for sample in samples:
  old=nmod_mat(sample,prime);new=C*old*C.transpose()
  stack.extend([[int(new[i,j]) for j in range(r)] for i in range(r)])
 achieved=nmod_mat(stack,prime).rank() if r else 0
 assert achieved==r,('additional projected common kernel unresolved',b['BlockIndex'],r,achieved)
 checks.append(dict(BlockIndex=b['BlockIndex'],Order=r,StackRank=achieved))
cones=dict(Passed=True,Schema='SU3-L10-finite-cone-projection-v1',Blocks=cone,NonemptyBlocks=348,Rows=4829,
          All116KnownWardNullsRetained=True,NoAdditionalCommonKernelCertified=True,
          CommonKernelWitnessSHA256=kr['WitnessSHA256'],CommonKernelPrime=prime,Checks=checks,
          Formula='new block = C * old exact Ward-reduced Hermitian block * C^dagger',
          NewCoordinates='delete the gauge pivot column after exact finite-form reparameterization',
          Seconds=time.monotonic()-started)
artifact('finite-cone-projection.json',cones)
log('exact-finite-SDP-coordinates-and-cones-ready',RawFiniteCoordinates=6653,EqualityRank=1315,Variables=5336,Blocks=348,Rows=4829)
