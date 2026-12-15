"""Small distributed scaling statistics; all exact source pencils stay in place.

Choosing integer exponents needs no extra exact elimination. Decimal estimates
only choose an invertible map; they are never feasibility or PSD certificates.
"""
import gzip,hashlib,json
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
@lru_cache(maxsize=20000)
def decimal_log2_bound(text):
 q=abs(F(text));assert q
 n=q.numerator;d=q.denominator;e=n.bit_length()-d.bit_length()
 if (n>d<<e) if e>=0 else (n<<(-e)>d):e+=1
 return e
def block_statistics(block,variables=488):
 assert block['Passed'] and block['CommonKernelRecheckPerformed'] and block['PhysicalVariables']==variables
 result=[];bi=block['BlockIndex']
 for point in block['Points']:
  kp=Path(point['KernelProofPath']);assert sha(kp)==point['KernelProofSHA256'];proof=read(kp)
  assert proof['Passed'] and proof['ReducedOrder']==point['ReducedOrder'] and proof['ExactChartSHA256']==block['ChartSHA256']
  n=point['ReducedOrder'];bounds=[None]*n;records=0
  for rec in point['Files']:
   assert sha(rec['NativeCachePath'])==rec['NativeSHA256']
   with gzip.open(rec['NativeCachePath'],'rt') as stream:
    for line in stream:
     k,b,i,j,text=line.split();k,b,i,j=map(int,[k,b,i,j]);assert b==bi+1 and 0<=k<=variables and 1<=i<=j<=n
     e=decimal_log2_bound(text);i-=1;j-=1
     bounds[i]=e if bounds[i] is None else max(bounds[i],e);bounds[j]=e if bounds[j] is None else max(bounds[j],e);records+=1
  rows=[-(e//2) if e is not None else 0 for e in bounds];columns=[None]*(variables+1)
  for rec in point['Files']:
   with gzip.open(rec['NativeCachePath'],'rt') as stream:
    for line in stream:
     k,b,i,j,text=line.split();k,i,j=map(int,[k,i,j]);e=decimal_log2_bound(text)+rows[i-1]+rows[j-1]
     columns[k]=e if columns[k] is None else max(columns[k],e)
  assert records==point['NativeRecords']
  result.append(dict(BlockIndex=bi,Point=point['Point'],Order=n,RowPowersTwo=rows,ColumnLog2Bounds=columns,
   NativeRecords=records,KernelProofPath=str(kp),KernelProofSHA256=point['KernelProofSHA256'],ZeroConeExactlyCertified=n==0,
   ExactParts=[dict(Path=f['ExactCachePath'],SHA256=f['ExactSHA256']) for f in point['Files']],
   ChartSHA256=block['ChartSHA256'],Passed=True,CommonKernelRecheckPerformed=True))
 return result
def global_plan(statistics,variables=488):
 assert len(statistics)==696 and {s['Point'] for s in statistics}=={'0.375','1.5'}
 charts={s['ChartSHA256'] for s in statistics};assert len(charts)==1
 plans={}
 for point in ['0.375','1.5']:
  blocks=sorted([s for s in statistics if s['Point']==point],key=lambda b:b['BlockIndex'])
  assert [b['BlockIndex'] for b in blocks]==list(range(348)) and all(b['Passed'] for b in blocks)
  norms=[None]*(variables+1)
  for b in blocks:
   assert len(b['ColumnLog2Bounds'])==variables+1
   for k,e in enumerate(b['ColumnLog2Bounds']):
    if e is not None:norms[k]=e if norms[k] is None else max(norms[k],e)
  powers=[0]+[-e if e is not None else 0 for e in norms[1:]]
  active=[b['BlockIndex'] for b in blocks if b['Order']>0];native={bi:j+1 for j,bi in enumerate(active)}
  for b in blocks:
   if b['Order']==0:assert b['ZeroConeExactlyCertified']
  plans[point]=dict(Point=point,Passed=True,Variables=variables,VariablePowersTwo=powers,Blocks=blocks,
   PhysicalToNativeBlock=[[b['BlockIndex'],native.get(b['BlockIndex'])] for b in blocks],
   NativeOrders=[b['Order'] for b in blocks if b['Order']>0],TotalPhysicalCones=348,
   NativeCones=len(active),ZeroCones=[b['BlockIndex'] for b in blocks if b['Order']==0],
   UnusedPSDCoefficientColumns=[k for k,e in enumerate(norms) if k and e is None])
 return dict(Passed=True,ChartSHA256=next(iter(charts)),Variables=variables,Points=plans,
  StatisticsAreNotFeasibilityCertificates=True,All348BlocksIncludedInSharedVariableScaling=True,
  ExactTransform='q=S*y; G_scaled=D*G(S*y)*D; c_scaled=S*c; Z_original=D*Z_scaled*D',
  OriginalCoordinatesAndExactPencilsRetained=True,ScaleObjectiveAndKeepInverseMapRequired=True,
  NumericExportPending=True,NewSDPStarted=False)
