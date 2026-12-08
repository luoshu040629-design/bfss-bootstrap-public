import gzip,hashlib,json,time
from functools import lru_cache
from pathlib import Path
from flint import fmpq,nmod_mat
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
D=R/'full-generation-20261130/contact-repair-v2';F=R/'finite-norm-sdp-20261204';K=D/'live-monitor-20261203/fixed-point-kernel-diagnostic';started=time.monotonic()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
pre=read(K/'prepare-result.json');assert pre['Passed'] and sha(K/'samples.json')==pre['SamplesSHA256'];s=read(K/'samples.json');p=s['Prime'];root=s['RealSqrt2'];imag=s['ImaginaryUnit']
cfg=read(F/'config.json');model=read(D/'exact-reduced-pencil/index.json');original=read(R/'ward-nullspace-complete-maps.json');faces={b['Block']:b for b in original['Blocks']}
@lru_cache(100000)
def rat(x):
 q=fmpq(x);return int(q.numerator)%p*pow(int(q.denominator)%p,p-2,p)%p
def q2(q):return (rat(q[0])+root*rat(q[1]))%p
def q4(q,dag=False):return (q2(q[:2])+(-imag if dag else imag)*q2(q[2:]))%p
checks=[];sourcehashes={}
for b in cfg['BlockRecords']:
 bi=b['OriginalBlockIndex'];path=K/('%03d.result.json'%bi);v=read(path);assert v['Passed'] and v['SamplesSHA256']==pre['SamplesSHA256'];sourcehashes[path.name]=sha(path)
 face=faces[b['Block']];n=face['OriginalOrder'];old=face['RetainedOrder'];native=model['Blocks'][bi]['OriginalPrincipalRows'];r=b['RetainedOrder']
 E=nmod_mat(n,old,p);Et=nmod_mat(old,n,p)
 for i,j,q in face['EmbeddingEntries']:E[i,j]=q4(q);Et[j,i]=q4(q,True)
 if b['IdentityProjection']:C=nmod_mat([[int(i==j) for j in range(len(native))] for i in range(r)],p)
 else:
  C=nmod_mat(r,len(native),p)
  for i,j,q in b['Projection']['Entries']:C[i,j]=q2(q)
 values=[]
 for mat in v['RetainedValues']:
  original_value=E*nmod_mat(mat,p)*Et
  selected=nmod_mat([[int(original_value[i,j]) for j in native] for i in native],p)
  projected=C*selected*C.transpose();values.append([[int(projected[i,j]) for j in range(r)] for i in range(r)])
 for group in s['FixedPointGroups']:
  stack=nmod_mat([row for k in group['SampleIndices'] for row in values[k]],p);rank=stack.rank()
  assert rank==r,('fixed-point additional common kernel',bi,group['Point'],r,rank)
  checks.append(dict(OriginalBlockIndex=bi,Point=group['Point'],Order=r,StackRank=rank))
out=dict(Passed=True,Prime=p,Points=[dict(Point=g['Point'],X2ExactRational=g['X2ExactRational'],Blocks=348,NoAdditionalCommonKernel=True) for g in s['FixedPointGroups']],
         Checks=checks,SourceBlockHashes=sourcehashes,SourceSamplesSHA256=pre['SamplesSHA256'],
         SourceFiniteConfigSHA256=sha(F/'config.json'),Known116NullsRemoved=True,PSDFeasibilityProved=False,StrictFeasibilityProved=False,
         Seconds=time.monotonic()-started)
(F/'fixed-point-kernel-validation.json').write_text(json.dumps(out,separators=(',',':')))
print(json.dumps({k:v for k,v in out.items() if k not in ('Checks','SourceBlockHashes')}))
