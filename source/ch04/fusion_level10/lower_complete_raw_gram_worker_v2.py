"""Extract three true principal truncations from the original complex Gram pencil."""
import base64,concurrent.futures,gzip,hashlib,json,os,shutil,tarfile,time,traceback
from collections import defaultdict
from pathlib import Path
from flint import fmpq

H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
D=R/'full-generation-20261130/contact-repair-v2'
ROOT=H/'complete-low-levels-679-v1'
START=time.monotonic()
SCRATCH=Path('/tmp/su3-high-Ward-lower-complete-679-raw-v2')

def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for chunk in iter(lambda:f.read(4*1024**2),b''):h.update(chunk)
 return h.hexdigest()

def read(path):return json.loads(Path(path).read_text())
def save(path,data):
 p=Path(path);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data,separators=(',',':'),ensure_ascii=True));t.replace(p)
def available():return int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))*1024
def emit(kind,**data):print(json.dumps(dict(Type=kind,Seconds=time.monotonic()-START,**data),separators=(',',':')),flush=True)

def extract(task):
 bi,packet,by_level,degree=task
 assert available()>24*1024**3,'Actual RAM reserve below 24 GiB'
 p=R/packet['Path'];assert sha(p)==packet['SHA256']
 rows={level:defaultdict(dict) for level in by_level};maps={level:{old:new for new,old in enumerate(rec['SelectedOriginalRows'])} for level,rec in by_level.items()}
 with gzip.open(p,'rt') as stream:
  header=json.loads(next(stream))
  for line in stream:
   obj=json.loads(line);col=obj['Coordinate'];assert 0<=col<6654
   for i,j,text in obj['Entries']:
    relevant=[level for level,m in maps.items() if i in m and j in m and m[i]<=m[j]]
    if not relevant:continue
    val=tuple(fmpq(v) for v in text);assert len(val)==4
    for level in relevant:
     a,b=maps[level][i],maps[level][j]
     for part in range(2):
      v=val[2*part:2*part+2]
      if not any(v):continue
      target=rows[level][a,b,part];old=target.get(col,(fmpq(0),fmpq(0)));q=(old[0]+v[0],old[1]+v[1])
      if any(q):target[col]=q
      elif col in target:del target[col]
 summaries=[]
 for level in sorted(by_level):
  rec=by_level[level];data=[];support=set()
  for (i,j,part),row in sorted(rows[level].items()):
   if i==j and part==1:assert not row,'Nonzero imaginary diagonal'
   if not row:continue
   assert all(degree[col]<=2*level for col in row),'Original canonical support exceeds the true moment truncation'
   support.update(row);data.append(dict(Label=['entry',bi,i,j,part],Entries=[[col,list(map(str,q))] for col,q in sorted(row.items())]))
  path=SCRATCH/('level-%d/forms/%03d.json.gz'%(level,bi));path.parent.mkdir(parents=True,exist_ok=True)
  with gzip.open(path,'wt',compresslevel=1) as stream:json.dump(dict(Block=bi,Order=rec['Order'],Forms=data),stream,separators=(',',':'))
  summary=dict(Passed=True,Level=level,OriginalBlockIndex=bi,Color=rec['Color'],Spin=rec['Spin'],RepresentationDimension=rec['RepresentationDimension'],Order=rec['Order'],SelectedOriginalRows=rec['SelectedOriginalRows'],Forms=len(data),Coefficients=sum(len(r['Entries']) for r in data),RawCoordinates=sorted(support),Path=str(path.relative_to(SCRATCH)),SHA256=sha(path),RawPacketPath=str(p),RawPacketSHA256=packet['SHA256'],NoOldEqualityEliminationUsed=True,NoLevel10ConditionalKernelUsed=True,ImaginaryDiagonalExactlyZero=True,CanonicalMomentSupportWithinTruncation=True)
  save(SCRATCH/('level-%d/results/%03d.json'%(level,bi)),summary);summaries.append(summary)
 return summaries

def main():
 assert available()>=64*1024**3,'Actual RAM startup gate below 64 GiB'
 assert shutil.disk_usage('/tmp').free>=16*1024**3,'Scratch free space below 16 GiB'
 selection=read(ROOT/'row-selection.json');index=read(D/'original-Gram-packets/index.json');assert index['Passed'] and index['NonzeroCoefficients']==86538121
 columns=read(D/'assembled-gram-ward-index.json');degree={}
 for case in columns['Cases']:
  nx,np,nf=case['Grade']
  for col in range(case['CoordinateOffset'],case['CoordinateOffset']+case['RealMoments']):
   assert col not in degree;degree[col]=2*nx+4*np+3*nf
 assert set(degree)==set(range(6654)) and degree[0]==0 and degree[426]==4 and degree[26]==8
 if SCRATCH.exists():assert not (SCRATCH/'extraction.json').exists(),'Existing completed scratch must be preserved, not overwritten'
 SCRATCH.mkdir(exist_ok=True);save(SCRATCH/'row-selection.json',selection)
 by_block={}
 for key,level in selection['Levels'].items():
  for rec in level['Blocks']:by_block.setdefault(rec['OriginalBlockIndex'],{})[int(key)]=rec
 packets={p['BlockIndex']:p for p in index['Artifacts']};tasks=[(bi,packets[bi],by_block[bi],degree) for bi in sorted(by_block,key=lambda i:-(R/packets[i]['Path']).stat().st_size)]
 configured=int(os.environ.get('SLURM_CPUS_PER_TASK','1'));workers=max(1,min(configured,int((available()-32*1024**3)//(4*1024**3))))
 emit('lower-raw-start',OriginalPackets=len(tasks),LevelBlocks={k:v['BlockCount'] for k,v in selection['Levels'].items()},Workers=workers,AvailableRAM=available(),Scratch=str(SCRATCH))
 results=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
  pending={pool.submit(extract,task):task[0] for task in tasks}
  for future in concurrent.futures.as_completed(pending):
   results.extend(future.result());emit('lower-raw-progress',OriginalPacketsDone=len({r['OriginalBlockIndex'] for r in results}),OriginalPacketsTotal=len(tasks),LevelBlocksDone={str(l):sum(r['Level']==l for r in results) for l in [6,7,9]},AvailableRAM=available())
 levels={}
 for l in [6,7,9]:
  data=sorted((r for r in results if r['Level']==l),key=lambda r:r['OriginalBlockIndex']);assert len(data)==selection['Levels'][str(l)]['BlockCount']
  levels[str(l)]=dict(Level=l,Blocks=len(data),ComplexRowOrder=sum(r['Order'] for r in data),Forms=sum(r['Forms'] for r in data),Coefficients=sum(r['Coefficients'] for r in data),RawCoordinateCount=len({c for r in data for c in r['RawCoordinates']}),BlocksData=data)
 result=dict(Passed=True,Stage='raw-full-decomposition-Gram-extracted-before-equality-elimination',Levels=levels,SourceRowSelectionSHA256=sha(ROOT/'row-selection.json'),OriginalPacketIndexSHA256=sha(D/'original-Gram-packets/index.json'),RawMoments=6654,NoLevel10AffineChartInherited=True,NoOldConditionalKernelUsed=True,NoEquationGeneratedOrDiscardedHere=True,NativeSDPReady=False,Level10JobsUnchanged=True,Workers=workers,Seconds=time.monotonic()-START)
 save(SCRATCH/'extraction.json',result)
 files=[dict(Path=str(p.relative_to(SCRATCH)),SHA256=sha(p),Bytes=p.stat().st_size) for p in sorted(SCRATCH.rglob('*')) if p.is_file()]
 save(SCRATCH/'archive-members.json',dict(Passed=True,Files=files))
 archive=SCRATCH.with_suffix('.tar.gz')
 with tarfile.open(archive,'w:gz',compresslevel=1) as tf:
  for p in sorted(SCRATCH.rglob('*')):
   if p.is_file():tf.add(p,arcname=str(p.relative_to(SCRATCH)),recursive=False)
 with archive.open('rb') as stream:
  offset=0
  for data in iter(lambda:stream.read(128*1024),b''):
   emit('archive-chunk',Offset=offset,Data=base64.b64encode(data).decode('ascii'),SHA256=hashlib.sha256(data).hexdigest());offset+=len(data)
 emit('lower-raw-complete',Passed=True,ArchiveSHA256=sha(archive),ArchiveBytes=archive.stat().st_size,FileCount=len(files)+1,Levels={k:{i:v for i,v in row.items() if i!='BlocksData'} for k,row in levels.items()},NativeSDPReady=False)

if __name__=='__main__':
 try:main()
 except BaseException:
  emit('lower-raw-error',Passed=False,Error=traceback.format_exc(),NoScientificJobStopped=True);raise
