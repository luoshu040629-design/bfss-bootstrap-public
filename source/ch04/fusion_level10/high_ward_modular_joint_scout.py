"""Finite-field joint rank preview; never admits or drops an exact equation."""
import gzip,hashlib,json,os,sys,time
from functools import lru_cache
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as stream:
  for data in iter(lambda:stream.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 from flint import nmod_mat,fmpz,ctx
 from finite_field import sqrt_mod
 ctx.threads=min(8,int(os.environ.get('SLURM_CPUS_PER_TASK','1')))
 prime=2**61+1
 while not fmpz(prime).is_prime():prime+=8
 root=sqrt_mod(2,prime);assert root*root%prime==2
 @lru_cache(maxsize=250000)
 def ratio(text):
  pieces=str(text).split('/');n=int(pieces[0])%prime;den=int(pieces[1])%prime if len(pieces)>1 else 1
  if not den:raise ZeroDivisionError('A source denominator vanishes at the scheduling prime')
  return n*pow(den,-1,prime)%prime
 def scalar(q):return (ratio(q[0])+root*ratio(q[1]))%prime
 def addto(row,j,q):
  q=(row.get(j,0)+q)%prime
  if q:row[j]=q
  else:row.pop(j,None)
 def axpy(out,row,c):
  for j,q in row.items():addto(out,j,c*q)
 def parse(row):return {j:v for j,q in row if (v:=scalar(q))}
 config=Path(os.environ['WARD_SCOUT_CONFIG']) if os.environ.get('WARD_SCOUT_CONFIG') else HERE/'general-task.json'
 cfg=read(config) if config.is_file() else {}
 assert cfg.get('ScoutPrime',prime)==prime,'All modular cohorts must use the same common prime'
 rows=[];sources=[];labels=[];metadata=[]
 for tag,count in [('015',163),('231',315),('123',664),('421',1117),('205',1113)]:
  receipt=read(H/('homogeneous-'+tag+'-complete-v1.json'));assert receipt['Passed'] and receipt['SourceCoverageComplete'];covered=set()
  for rec in receipt['Sources']:
   path=Path(rec['Path']);assert digest(path)==rec['SHA256'];raw=read(path)
   assert raw['AllQuantumContactsIncluded'] and raw['NoUndefinedMomentAssignedZero']
   assert not covered.intersection(raw['SelectedSourceIndices']);covered.update(raw['SelectedSourceIndices'])
   rows.extend(parse(row) for row in raw['Rows']);labels.extend([tag]*len(raw['Rows']));sources.append(rec)
   assert len(raw['Rows'])==2*len(raw['SelectedSourceIndices'])
   metadata.extend(dict(Sector=tag,SourceIndex=i,RealPart=part,InputPath=str(path),ModularOnly=False) for i in raw['SelectedSourceIndices'] for part in [0,1])
  assert covered==set(range(count))
 assert len(rows)==6744
 exact_input_rows=len(rows);preview_cohorts=[]
 for rec in cfg.get('PreviewInputs',[]):
  path=Path(rec['Path']);assert H in path.resolve().parents and digest(path)==rec['SHA256'];raw=read(path)
  assert raw['Passed'] and raw['ModularScoutOnly'] and not raw['ExactEquationsCertified'] and not raw['FinalSDPInput']
  assert raw['Prime']==prime and raw['AllQuantumContactsIncluded'] and raw['NoUndefinedMomentAssignedZero']
  tag=''.join(map(str,raw['SourceGrade']));assert tag in ['801','611','503','313']
  assert len(raw['Rows'])==2*len(raw['SelectedSourceIndices'])
  rows.extend(parse(row) for row in raw['Rows']);labels.extend([tag]*len(raw['Rows']));sources.append(rec);preview_cohorts.append(tag)
  metadata.extend(dict(Sector=tag,SourceIndex=i,RealPart=part,InputPath=str(path),ModularOnly=True) for i in raw['SelectedSourceIndices'] for part in [0,1])
 assert len({(m['Sector'],m['SourceIndex'],m['RealPart']) for m in metadata})==len(rows),'A source row was supplied twice'
 progress('loading-finite-field-affine-map',Rows=len(rows),Prime=prime)
 d=R/'full-generation-20261130/contact-repair-v2';index=read(d/'global-Ward/global-elimination-index.json');assert index['IndependentEqualityRank']==1315
 back={};free=set(index['FreeOriginalCoordinates'])
 for rec in index['Components']:
  path=R/rec['Path'];assert digest(path)==rec['SHA256']
  with gzip.open(path,'rt') as stream:
   next(stream)
   for line in stream:
    item=json.loads(line);back[item['Coordinate']]=parse(item['Entries'])
 basis=[]
 for name in ['general-stageA-rank-join-v1-complete/incremental-affine-equalities.json','general-parallel-boundary-rank-v1-complete/combined-boundary-basis.json','general-lower-contact-rank-v1-complete/combined-boundary-basis.json']:
  raw=read(H/name);assert raw['Passed'];basis.extend(parse(row) for row in raw['Rows'])
 basis.sort(key=min);assert len(basis)==1311 and len({min(row) for row in basis})==1311
 rules={}
 for row in reversed(basis):
  pivot=min(row);scale=pow(row[pivot],-1,prime);out={}
  for j,q in row.items():
   if j==pivot:continue
   value=(-scale*q)%prime
   if j in rules:axpy(out,rules[j],value)
   else:addto(out,j,value)
  rules[pivot]=out
 fixed=read(R/'finite-norm-sdp-20261204/finite-ward-gap-physical-fixed-v1/result.json');kernel=Path(fixed['Groups'][0]['KernelPath']);assert digest(kernel)==fixed['Groups'][0]['KernelSHA256']
 with gzip.open(kernel,'rt') as stream:released=[parse(row) for row in json.load(stream)['Vectors']]
 assert len(released)==3
 finite=read(H.parent/'finite-norm-sdp-20261204/finite-moment-coordinates.json');safe=read(R/'finite-norm-sdp-20261204/finite-ward-sdp-v1/chart.json')
 gauges=[parse(finite['Direction']),parse(safe['GaugeDirection'])]
 used=sorted({j for row in rows for j in row});raw_position={j:i for i,j in enumerate(used)};compiled=[]
 for number,j in enumerate(used):
  if j>=6654:
   assert j<6785;compiled.append({j-6787:1});continue
  base=back.get(j)
  if base is None:assert j in free;base={j:1}
  base=dict(base)
  for k,vector in enumerate(released):addto(base,6654+k,vector.get(j,0))
  out={}
  for k,q in base.items():
   if k in rules:axpy(out,rules[k],q)
   else:addto(out,k,q)
  for k,vector in enumerate(gauges):addto(out,-2+k,vector.get(j,0))
  compiled.append(out)
  if number%512==0:progress('compiling-modular-quotient-rules',Completed=number,Total=len(used))
 columns=sorted({j for row in compiled for j in row});position={j:i for i,j in enumerate(columns)}
 assert all(j not in rules for j in columns) and all(j>=-133 for j in columns)
 transform=nmod_mat(len(used),len(columns),prime)
 for i,row in enumerate(compiled):
  for j,q in row.items():transform[i,position[j]]=q
 matrix=nmod_mat(len(rows),len(columns),prime);batch=64
 for start in range(0,len(rows),batch):
  group=rows[start:start+batch];raw=nmod_mat(len(group),len(used),prime)
  for i,row in enumerate(group):
   for j,q in row.items():raw[i,raw_position[j]]=q
  output=raw*transform
  for i in range(len(group)):
   for j in range(len(columns)):matrix[start+i,j]=output[i,j]
  progress('batched-native-modular-affine-substitution',Completed=min(start+batch,len(rows)),Total=len(rows),Columns=len(columns))
 nuisance=[i for i,j in enumerate(columns) if j<0]
 negative=nmod_mat([[matrix[i,j] for j in nuisance] for i in range(len(rows))],prime)
 _,nrank=negative.rref();progress('joint-modular-original-row-selection',Rows=len(rows),Columns=len(columns),NuisanceRank=int(nrank))
 reduced,rank=matrix.transpose().rref();chosen=[next(j for j in range(len(rows)) if reduced[i,j]) for i in range(rank)]
 priorities=[dict(metadata[i],OriginalInputIndex=i) for i in chosen]
 save('modular-priority-original-rows.json',dict(SelectedOriginalInputIndices=chosen,SourceSectors=labels,Sources=sources,Prime=prime,SquareRoot2=root,
  SelectedSourceRows=priorities,AdditionalModularInputRows=len(rows)-exact_input_rows,AdditionalSelectedModularRows=sum(i>=exact_input_rows for i in chosen),
  ModularJointRank=int(rank),ModularNuisanceRank=int(nrank),TentativePhysicalRank=2623+int(rank)-int(nrank),
  ExactRowDeletionAuthorized=False,ExactRankCertified=False,UseForSchedulingOnly=True,Legacy196RowsIncluded=False,
  AuxiliaryColumnsRetained=list(range(-133,-2)),NullActionsRetained=[-2,-1],ReleasedDirectionsRetained=[6654,6655,6656]))
 save('result.json',dict(Passed=True,InputRealRows=len(rows),Cohorts=['015','231','123','421','205']+sorted(set(preview_cohorts)),Prime=prime,PrimeBits=prime.bit_length(),
  AdditionalModularInputRows=len(rows)-exact_input_rows,AdditionalSelectedModularRows=sum(i>=exact_input_rows for i in chosen),
  ModularJointRank=int(rank),ModularNuisanceRank=int(nrank),TentativePhysicalRank=2623+int(rank)-int(nrank),SelectedOriginalRows=len(chosen),
  ExactlyCertifiedRankUnchanged=3383,Legacy196CouplingsQuarantined=True,NoSourcePruned=True,NoScientificJobStopped=True,
  NewSDPStarted=False,ExactCertificationRequired=True,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
