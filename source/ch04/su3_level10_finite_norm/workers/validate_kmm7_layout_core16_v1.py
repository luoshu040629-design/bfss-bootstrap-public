"""Check every cone and the exact physical-node mapping after a short restart."""
import hashlib,json,re
from decimal import Decimal as D,getcontext
from pathlib import Path
getcontext().prec=200
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a');U=R/'finite-norm-sdp-20261204/finite-form-strictness-v2';folder=U/'k-minmax-seven-v1/core16-layout-348-v1';meta=json.loads((folder/'ready.json').read_text());assert hashlib.sha256((folder/'input.dat-s').read_bytes()).hexdigest()==meta['InputSHA256']
def matrix(path):
 t=path.read_text().split();h,w=map(int,t[:2]);v=list(map(D,t[2:]));assert len(v)==h*w;return h,w,v
_,_,x=matrix(folder/'out/x.txt');assert len(x)==1 and 1<x[0]<D('3.000001');worst=D(0);dual=D(0)
for b,n in enumerate(meta['Orders']):
 sign=1 if b%2==0 else -1;bound=D(1000000-b if sign==1 else 3000000+b)/1000000;expected=sign*(x[0]-bound);assert expected>0
 h,w,v=matrix(folder/'out'/('X_matrix_%d.txt'%b));assert h==w==n
 for k,a in enumerate(v):worst=max(worst,abs(a-(expected if k//n==k%n else D(0))))
 h,w,v=matrix(folder/'out'/('Y_matrix_%d.txt'%b));assert h==w==n
 for i in range(n):assert v[i*n+i]>0;dual+=sign*v[i*n+i]
 for i in range(n):
  for j in range(n):
   if i!=j:assert abs(v[i*n+j])<D('1e-110')
assert worst<D('1e-110') and abs(dual-1)<D('1e-110'),(str(worst),str(dual))
text=(folder/'slurm-step.stdout').read_text();assert text.count('Block Grid Mapping')==1 and 'Start timing run' not in text;mapping={}
for line in text[text.index('Block Grid Mapping'):].splitlines()[3:]:
 m=re.match(r'^(\d+)\s+(\d+)\s+([\d.e+\-]+)\s*\{(.*)\}\s*$',line)
 if m:
  node=int(m[1]);assert str(node) not in mapping and int(m[2])==16;entries=[(int(i),int(n)) for i,n in re.findall(r'(\d+)\((\d+)\)',m[4])];assert all(meta['Orders'][i]==n for i,n in entries);mapping[str(node)]=[i for i,n in entries]
 if len(mapping)==meta['Nodes']:break
assert set(mapping)==set(map(str,range(meta['Nodes']))) and sorted(i for group in mapping.values() for i in group)==list(range(348))
result=dict(Passed=True,Nodes=mapping,NodeCount=meta['Nodes'],Ranks=meta['Ranks'],RanksPerNode=16,Orders=meta['Orders'],Blocks=348,All348PrimalConesVerified=True,All348DualConesVerified=True,KnownInteriorAffineStepVerified=True,MaximumConeError=str(worst),DualStationarityError=str(abs(dual-1)),ReturnedX=str(x[0]),OptimumNotRequiredForLayoutTest=True,PrecisionBits=512,OriginalJobID=meta['JobID'],OriginalStepID=meta['StepID']);p=U/'k-minmax-seven-v1/layout-core16-348-v1.json';tmp=p.with_name(p.name+'.tmp');tmp.write_text(json.dumps(result,indent=2));tmp.replace(p);print(json.dumps({k:v for k,v in result.items() if k not in ['Nodes','Orders']}))
