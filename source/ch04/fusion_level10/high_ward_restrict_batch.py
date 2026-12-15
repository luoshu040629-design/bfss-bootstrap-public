"""Substitute a completed Stage-A shard into the existing finite chart in parallel."""
import gzip,hashlib,json,multiprocessing,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
D=R/'full-generation-20261130/contact-repair-v2';FROOT=R/'finite-norm-sdp-20261204'
START=time.monotonic();BACK={};FREE=set();VECTORS=[];GAUGES=[]
import ward_auxiliary as A
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def dot(left,right):
 value=A.ZERO
 for j,q in right.items():
  if j in left:value=A.add(value,A.mul(left[j],q))
 return value


def restrict(packet):
 index,raw=packet;original={j:A.parse(q) for j,q in raw if A.parse(q)!=A.ZERO};out={}
 for j,c in original.items():
  if j in BACK:A.axpy(out,BACK[j],c)
  else:
   assert j in FREE
   value=A.add(out.get(j,A.ZERO),c)
   if value!=A.ZERO:out[j]=value
   else:out.pop(j,None)
 assert set(out)<=FREE
 for k,vector in enumerate(VECTORS):
  value=dot(original,vector)
  if value!=A.ZERO:out[6654+k]=value
 for vector in GAUGES:
  assert dot(original,vector)==A.ZERO,'New row acts on a hidden Gram-null direction; joint auxiliary treatment is required'
 return index,out


def main():
 global BACK,FREE,VECTORS,GAUGES
 cfg=read(HERE/'general-task.json');label='general-stageA-s'+str(cfg['Index']+1).zfill(2)+'-v2';root=H/(label+'-complete')
 result=read(root/'result.json');assert result['Passed'] and result['ShardSourceCoverageComplete']
 input_rows=[];locations=[];files=[]
 for task in result['Completed']:
  path=Path(task['ExternalRawRows']) if task.get('ExternalRawRows') else root/'pairs'/task['Tag']/'raw-real-ward-rows.json'
  digest=sha(path)
  if task.get('ExternalRawRowsSHA256'):assert digest==task['ExternalRawRowsSHA256']
  data=read(path);assert data['Passed'];file_index=len(files)
  files.append(dict(Path=str(path),SHA256=digest,Rows=len(data['Rows'])))
  for row_index,row in enumerate(data['Rows']):
   locations.append([file_index,row_index]);input_rows.append(row)
 progress('loading-existing-affine-map',Rows=len(input_rows),Shard=cfg['Index'])
 elpath=D/'global-Ward/global-elimination-index.json';el=read(elpath)
 assert el['Passed'] and el['ExactRankCertified'] and el['IndependentEqualityRank']==1315
 FREE=set(el['FreeOriginalCoordinates'])
 for component in el['Components']:
  path=R/component['Path'];assert sha(path)==component['SHA256']
  with gzip.open(path,'rt') as stream:
   next(stream)
   for line in stream:
    record=json.loads(line);back={j:A.parse(q) for j,q in record['Entries']};assert set(back)<=FREE
    BACK[record['Coordinate']]=back
 fixedpath=FROOT/'finite-ward-gap-physical-fixed-v1/result.json';fixed=read(fixedpath)
 assert fixed['Passed'] and fixed['AllOldPhysicalFreeCoordinatesUnchanged'];group=fixed['Groups'][0]
 path=Path(group['KernelPath']);assert sha(path)==group['KernelSHA256']
 with gzip.open(path,'rt') as stream:vectors=json.load(stream)['Vectors']
 assert len(vectors)==3
 VECTORS=[{j:A.parse(q) for j,q in vector} for vector in vectors]
 finite=read(H.parent/'finite-norm-sdp-20261204/finite-moment-coordinates.json')
 safe=read(FROOT/'finite-ward-sdp-v1/chart.json')
 GAUGES=[{j:A.parse(q) for j,q in vector} for vector in [finite['Direction'],safe['GaugeDirection']]]
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);restricted=[];source_indices=[];zeros=0
 progress('substituting-new-rows-only',Completed=0,Total=len(input_rows),Workers=workers)
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for completed,(index,row) in enumerate(pool.imap(restrict,enumerate(input_rows),chunksize=8),1):
   if row:restricted.append(row);source_indices.append(locations[index])
   else:zeros+=1
   if completed%128==0:progress('substituting-new-rows-only',Completed=completed,Total=len(input_rows),NonzeroRows=len(restricted),Workers=workers)
 # Worker pools are closed before FLINT starts any threaded matrix work.
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_q2_rref import exact_rref
 progress('exact-incremental-row-reduction',InputRows=len(restricted))
 basis,proof=exact_rref(restricted,threads=workers)
 def serial(row):return [[j,[str(q[0]),str(q[1])]] for j,q in sorted(row.items())]
 save('restricted-incremental-basis.json',dict(Passed=True,Rows=[serial(row) for row in basis],Proof=proof,
   SourceFiles=files,NonzeroInputLocations=source_indices,ZeroRows= zeros,
   OldFullEliminationSHA256=sha(elpath),FixedFiniteKernelProofSHA256=sha(fixedpath),
   BothHiddenGaugeDirectionsAnnihilated=True,OldEqualitiesReeliminated=False,
   AuxiliaryMomentsSetToZero=False,PhysicalDomainCertifiedUnconditionally=False))
 save('result.json',dict(Passed=True,Shard=cfg['Index'],RawRows=len(input_rows),NonzeroRestrictedRows=len(restricted),
   RestrictedBasisRank=len(basis),ExactAllInputRowReplay=proof['AllInputRowsReplayed'],
   BasisSHA256=sha(S/'restricted-incremental-basis.json'),Workers=workers,
   OldEqualitiesReeliminated=False,FullHighWardExtensionComplete=False,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
