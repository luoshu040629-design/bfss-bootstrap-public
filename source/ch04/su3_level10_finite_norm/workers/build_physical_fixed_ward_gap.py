"""Remove changes of the old physical free coordinates from the gap directions."""
import gzip,hashlib,json,os,re,time,traceback
from functools import lru_cache
from pathlib import Path
from flint import fmpq
import finite_ward_admission as A
R,D,H=A.R,A.D,A.H;F=R/'finite-norm-sdp-20261204';root=F/'finite-ward-gap-physical-fixed-v1';root.mkdir(exist_ok=True);started=time.monotonic();Z=(fmpq(0),fmpq(0));ONE=(fmpq(1),fmpq(0));targets=[0,26,426]
def save(name,d):
 p=root/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,indent=2));os.replace(str(t),str(p))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
@lru_cache(120000)
def parse(q):return tuple(fmpq(v) for v in q)
try:
 original_path=F/'finite-ward-exact-gaps-v1/result.json';original=A.read(original_path);assert original['Passed'] and original['ExactRankGapCertified'] and original['AdditionalIndependentEqualities']==3
 elpath=D/'global-Ward/global-elimination-index.json';assert A.sha(elpath)=='8d997fd680f4b6ccf0b5534d88b55642f9d388b49451c7bf2b7cfa6bf3404f12';el=A.read(elpath);physicalpath=D/'global-Ward/physical-coordinates-index.json';physical=A.read(physicalpath);assert physical['ExactlyInvertible'] and physical['GlobalEliminationSHA256']==A.sha(elpath)
 values={j:[ONE if j==t else Z for t in targets] for j in physical['PhysicalFreeOriginalCoordinates']}
 for exchange in physical['Exchanges']:
  row=[Z]*3
  for j,q in exchange['OldFreeCoordinateBackmap']:
   c=parse(tuple(q));row=[add(a,mul(c,b)) for a,b in zip(row,values[j])]
  values[exchange['ReplacedOldFreeCoordinate']]=row
 for component in el['Components']:
  p=R/component['Path'];assert A.sha(p)==component['SHA256']
  with gzip.open(p,'rt') as stream:
   header=json.loads(next(stream));assert header['AllOriginalRowsReplayedExactly']
   for line in stream:
    row=json.loads(line);v=[Z]*3
    for j,q in row['Entries']:
     if not any(a!=Z for a in values[j]):continue
     c=parse(tuple(q));v=[add(a,mul(c,b)) for a,b in zip(v,values[j])]
    values[row['Coordinate']]=v
 assert set(values)==set(range(6654))
 for j in physical['PhysicalFreeOriginalCoordinates']:assert values[j]==[ONE if j==t else Z for t in targets]
 source_info=A.read(D/'global-Ward/assembly-result.json');source=R/source_info['Path'];assert A.sha(source)==source_info['SHA256'];sums=[[Z]*3 for _ in range(13157)];columns=0
 with gzip.open(source,'rt') as stream:
  next(stream)
  for line in stream:
   match=re.search(r'"Column"\s*:\s*(\d+)',line[:120]);assert match;j=int(match.group(1))
   if not any(v!=Z for v in values[j]):continue
   row=json.loads(line)
   for i,q in row['Entries']:
    c=parse(tuple(q));sums[i]=[add(a,mul(c,b)) for a,b in zip(sums[i],values[j])]
   columns+=1
   if columns%200==0:save('progress.json',dict(Stage='replaying-old-physical-parameter-kernels',Columns=columns,Seconds=time.monotonic()-started))
 assert all(v==Z for row in sums for v in row),'old physical parameter direction fails original Ward replay'
 vectors=[];source_kernels=[]
 for group in sorted(original['Groups'],key=lambda g:g['GroupID']):
  p=Path(group['KernelPath']);assert A.sha(p)==group['KernelSHA256'];source_kernels.append(dict(Path=str(p),SHA256=group['KernelSHA256']))
  with gzip.open(p,'rt') as stream:data=json.load(stream)
  for row in data['Vectors']:
   v={j:parse(tuple(q)) for j,q in row};adjust=[v.get(t,Z) for t in targets];u={}
   for j in range(6654):
    q=v.get(j,Z)
    for c,t in zip(adjust,values[j]):q=sub(q,mul(c,t))
    if q!=Z:u[j]=q
   assert all(u.get(j,Z)==Z for j in physical['PhysicalFreeOriginalCoordinates']);vectors.append(u)
 assert len(vectors)==3
 kernel=root/'physical-fixed-kernels.json.gz'
 with gzip.open(kernel,'wt',compresslevel=1) as stream:json.dump(dict(Vectors=[[[j,[str(q) for q in v]] for j,v in sorted(u.items())] for u in vectors]),stream,separators=(',',':'))
 out=dict(Passed=True,ExactRankGapCertified=True,AdditionalIndependentEqualities=3,Groups=[dict(GroupID=0,KernelPath=str(kernel),KernelSHA256=A.sha(kernel))],OriginalGapProofSHA256=A.sha(original_path),SourceKernels=source_kernels,OldPhysicalCoordinateMapSHA256=A.sha(physicalpath),OldEliminationSHA256=A.sha(elpath),All13157OldWardRowsReplayedForThreeParameterDirections=True,AllOldPhysicalFreeCoordinatesUnchanged=True,PhysicalParametersRemoved=targets,PreservedIndependentFullConstraintResidualsByExactOldKernelSubtraction=True,PhysicalInvalidityClaimed=False,NumericalBoundCertified=False,Seconds=time.monotonic()-started);save('result.json',out);print(json.dumps(out),flush=True)
except BaseException:save('error.json',dict(Passed=False,Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
