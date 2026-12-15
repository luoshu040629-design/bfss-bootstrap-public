"""Select whole admitted original equations before any high-level elimination."""
import concurrent.futures,gzip,json,os,tarfile,base64,hashlib,time,traceback
from pathlib import Path
from flint import fmpq
import lower_complete_raw_gram_worker_v2 as G
ROOT=G.ROOT;R=G.R;H=G.H;D=G.D;START=time.monotonic();SCRATCH=Path('/tmp/su3-high-Ward-lower-complete-679-equations-v1')
sha=G.sha;save=G.save;read=G.read;available=G.available
def emit(kind,**data):print(json.dumps(dict(Type=kind,Seconds=time.monotonic()-START,**data),separators=(',',':')),flush=True)
def load_source(task):
 index,source,degrees=task;p=Path(source['Path']);assert sha(p)==source['SHA256']
 with p.open('rb') as f:compressed=f.read(2)==b'\x1f\x8b'
 with (gzip.open(p,'rt') if compressed else p.open()) as f:data=json.load(f)
 forms='Forms' in data
 if not forms:assert data['Passed']
 rows=[r['Entries'] for r in data['Forms']] if forms else data['Rows'];assert len(rows)==source['Rows']
 selected={l:[] for l in [6,7,9]};stats={l:dict(Selected=0,RejectedOutsideMomentTruncation=0,RejectedAuxiliary=0,RejectedIndividualNorm=0,Zero=0) for l in selected}
 support=set();source_grade=data.get('SourceGrade',data.get('Task',{}).get('SourceGrade'))
 for ri,row in enumerate(rows):
  canonical={}
  for j,text in row:
   j=int(j);q=tuple(fmpq(v) for v in text);assert len(q)==2;old=canonical.get(j,(fmpq(0),fmpq(0)));q=old[0]+q[0],old[1]+q[1]
   if any(q):canonical[j]=q
   elif j in canonical:del canonical[j]
  keys=set(canonical);support.update(keys)
  for l in selected:
   s=stats[l]
   if not keys:s['Zero']+=1;continue
   if any(j<0 or j>=6654 for j in keys):s['RejectedAuxiliary']+=1;continue
   if any(degrees[j][0]>2*l for j in keys):s['RejectedOutsideMomentTruncation']+=1;continue
   if any(degrees[j][1]>=18 for j in keys):s['RejectedIndividualNorm']+=1;continue
   selected[l].append(dict(SourceFileIndex=index,OriginalRow=ri,Entries=[[j,list(map(str,q))] for j,q in sorted(canonical.items())]));s['Selected']+=1
 return dict(Index=index,InputRows=len(rows),SourceGrade=source_grade,Selection=selected,Statistics=stats,AuxiliaryCoordinates=sorted(j for j in support if j>=6654 or j<0))
def main():
 assert available()>=64*1024**3
 profile_path=H/'sparse-joint-distributed-cache-v1/raw-joint-profile.json';profile=read(profile_path);assert profile['InputRows']==61906 and not profile['Legacy196RowsIncluded'] and not profile['DenseOldAffineMapUsed']
 assert read(ROOT/'raw-gram-extraction-v2/result.json')['AllMembersSHA256Verified']
 degree={}
 for case in read(D/'assembled-gram-ward-index.json')['Cases']:
  nx,np,nf=case['Grade']
  for j in range(case['CoordinateOffset'],case['CoordinateOffset']+case['RealMoments']):degree[j]=(2*nx+4*np+3*nf,2*nx+np)
 assert set(degree)==set(range(6654))
 SCRATCH.mkdir(exist_ok=True);assert not (SCRATCH/'extraction.json').exists()
 sources=profile['SourceFiles'];workers=max(1,min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),int((available()-32*1024**3)//(4*1024**3))));emit('lower-equations-start',InputFiles=len(sources),InputRows=61906,Workers=workers)
 result=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
  pending={pool.submit(load_source,(i,source,degree)):i for i,source in enumerate(sources)}
  for future in concurrent.futures.as_completed(pending):
   result.append(future.result());emit('lower-equations-progress',SourceFilesDone=len(result),SourceFilesTotal=len(sources),SelectedRows={str(l):sum(len(r['Selection'][l]) for r in result) for l in [6,7,9]},AvailableRAM=available())
 result.sort(key=lambda r:r['Index']);assert sum(r['InputRows'] for r in result)==61906
 levels={}
 for l in [6,7,9]:
  rows=[v for r in result for v in r['Selection'][l]];coords=sorted({j for r in rows for j,q in r['Entries']});path=SCRATCH/('level-%d-original-whole-equations.json.gz'%l)
  provenance=[dict(SourceFileIndex=r['Index'],Source=sources[r['Index']],SourceGrade=r['SourceGrade'],Statistics=r['Statistics'][l],AuxiliaryCoordinatesNotSetToZero=r['AuxiliaryCoordinates']) for r in result]
  with gzip.open(path,'wt',compresslevel=1) as f:json.dump(dict(Passed=True,Level=l,Rows=rows,Sources=provenance,RowsAreWholeOriginalEquations=True,NoIndividualRadicalSplitting=True,AuxiliaryMomentsNeverSetToZero=True,HigherLevelJointRREFNotUsed=True,CanonicalWeightedMomentLimit=2*l,IndividualMomentGrowthStrictlyBelow9=True,WholeRowsRequiringAuxiliaryOrHigherCoordinatesQuarantined=True),f,separators=(',',':'))
  levels[str(l)]=dict(Level=l,SelectedNonzeroWholeRealEquations=len(rows),RawCoordinateCount=len(coords),RawCoordinates=coords,Path=path.name,SHA256=sha(path),ZeroRows=sum(r['Statistics'][l]['Zero'] for r in result),RejectedAuxiliaryRows=sum(r['Statistics'][l]['RejectedAuxiliary'] for r in result),RejectedOutsideMomentTruncation=sum(r['Statistics'][l]['RejectedOutsideMomentTruncation'] for r in result),RejectedIndividualNorm=sum(r['Statistics'][l]['RejectedIndividualNorm'] for r in result),IndependentExactRank=None)
 extraction=dict(Passed=True,Stage='whole-original-equations-selected-before-independent-elimination',Levels=levels,InputRows=61906,InputProfileSHA256=sha(profile_path),NoOldEqualityEliminationUsed=True,WholeCanonicalSupportUsed=True,NoUndefinedMomentSetToZero=True,NoFullFiniteNConstraintCompletenessClaim=True,NativeSDPReady=False,Level10JobsUnchanged=True,Seconds=time.monotonic()-START)
 save(SCRATCH/'extraction.json',extraction)
 files=[dict(Path=str(p.relative_to(SCRATCH)),SHA256=sha(p),Bytes=p.stat().st_size) for p in sorted(SCRATCH.rglob('*')) if p.is_file()];save(SCRATCH/'archive-members.json',dict(Passed=True,Files=files));archive=SCRATCH.with_suffix('.tar.gz')
 with tarfile.open(archive,'w:gz',compresslevel=1) as tf:
  for p in sorted(SCRATCH.iterdir()):
   if p.is_file():tf.add(p,arcname=p.name,recursive=False)
 with archive.open('rb') as stream:
  offset=0
  for data in iter(lambda:stream.read(128*1024),b''):
   emit('archive-chunk',Offset=offset,Data=base64.b64encode(data).decode('ascii'),SHA256=hashlib.sha256(data).hexdigest());offset+=len(data)
 emit('lower-equations-complete',Passed=True,ArchiveSHA256=sha(archive),ArchiveBytes=archive.stat().st_size,FileCount=len(files)+1,Levels={k:{i:v for i,v in row.items() if i!='RawCoordinates'} for k,row in levels.items()},NativeSDPReady=False)
if __name__=='__main__':
 try:main()
 except BaseException:emit('lower-equations-error',Passed=False,Error=traceback.format_exc(),NoScientificJobStopped=True);raise
