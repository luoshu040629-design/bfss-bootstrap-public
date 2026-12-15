"""Independent exact low-level elimination; no higher-level affine chart is read."""
import base64,concurrent.futures,gzip,hashlib,json,os,tarfile,time,traceback
from pathlib import Path
from flint import fmpz
import high_ward_sparse_joint as J
import lower_complete_raw_gram_worker_v2 as G
ROOT=G.ROOT;R=G.R;H=G.H;D=G.D;START=time.monotonic();SCRATCH=Path('/tmp/su3-high-Ward-lower-complete-679-exact-v1');sha=G.sha;save=G.save;read=G.read;available=G.available
def emit(kind,**data):print(json.dumps(dict(Type=kind,Seconds=time.monotonic()-START,**data),separators=(',',':')),flush=True)
def eliminate(task):
 l,ci,rows=task;columns=sorted({j for r in rows for j in r});p=2**61-1;root=pow(2,(p+1)//4,p);assert root*root%p==2
 def progress(stage,**d):save(SCRATCH/('level-%d/component-%03d-progress.json'%(l,ci)),dict(Stage=stage,Level=l,Component=ci,Seconds=time.monotonic()-START,**d))
 for attempt in range(3):
  if attempt:
   p+=8
   while not fmpz(p).is_prime():p+=8
   root=pow(2,(p+1)//4,p);assert root*root%p==2
  progress('modular-scheduling-plus-embedding',Rows=len(rows),Columns=len(columns),Attempt=attempt)
  plus=J.modular_plan(rows,columns,p,root);progress('modular-scheduling-minus-embedding',Rows=len(rows),Columns=len(columns),Attempt=attempt);minus=J.modular_plan(rows,columns,p,-root%p)
  plan=plus if plus['Rank']>=minus['Rank'] else minus
  try:basis,proof=J.exact_component(rows,columns,plan,1,progress);break
  except ArithmeticError:
   if attempt==2:raise
 assert proof['Passed'] and proof['AllInputRowsReplayed']
 path=SCRATCH/('level-%d/component-%03d-basis.json.gz'%(l,ci));path.parent.mkdir(exist_ok=True)
 with gzip.open(path,'wt',compresslevel=1) as f:json.dump(dict(Passed=True,Rows=[J.serial(row) for row in basis],Proof=proof),f,separators=(',',':'))
 progress('exact-component-complete',Rank=len(basis),AllInputRowsReplayed=True)
 return dict(Level=l,Component=ci,Rank=len(basis),InputRows=len(rows),Path=str(path.relative_to(SCRATCH)),SHA256=sha(path),Proof=proof)
def main():
 assert available()>=64*1024**3;SCRATCH.mkdir(exist_ok=True);assert not (SCRATCH/'extraction.json').exists()
 eroot=ROOT/'equation-selection-v1';receipt=read(eroot/'result.json');assert receipt['AllMembersSHA256Verified'];eindex=read(receipt['Extraction']);groot=ROOT/'raw-gram-extraction-v2';greceipt=read(groot/'result.json');gram=read(greceipt['Extraction'])
 tasks=[];levels={}
 for l in [6,7,9]:
  item=eindex['Levels'][str(l)];path=eroot/'complete'/item['Path'];assert sha(path)==item['SHA256']
  with gzip.open(path,'rt') as f:equations=json.load(f)
  rawrows=[J.parse(row['Entries']) for row in equations['Rows']];assert len(rawrows)==item['SelectedNonzeroWholeRealEquations']
  visible={j for block in gram['Levels'][str(l)]['BlocksData'] for j in block['RawCoordinates']};allcols={j for row in rawrows for j in row}|visible|{0,26,426};assert all(0<=j<6654 for j in allcols)
  order=sorted(allcols-{0,26,426})+[26,426,0];position={j:i for i,j in enumerate(order)};rows=[{position[j]:q for j,q in row.items()} for row in rawrows];groups=J.components(rows)
  levels[str(l)]=dict(Level=l,OriginalCoordinateOrder=order,Rows=len(rows),Components=len(groups),RawCoordinates=len(order),GramVisibleRawCoordinates=sorted(visible),ExactRank=None)
  for ci,indices in enumerate(groups):tasks.append((l,ci,[rows[i] for i in indices]))
 workers=max(1,min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),int((available()-32*1024**3)//(4*1024**3)),len(tasks)));emit('lower-exact-start',Levels={k:{i:v for i,v in row.items() if i not in ['OriginalCoordinateOrder','GramVisibleRawCoordinates']} for k,row in levels.items()},Workers=workers)
 done=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
  pending={pool.submit(eliminate,task):(task[0],task[1]) for task in sorted(tasks,key=lambda x:-len(x[2]))}
  for future in concurrent.futures.as_completed(pending):
   done.append(future.result());emit('lower-exact-progress',CompletedComponents=len(done),ExpectedComponents=len(tasks),Last={k:v for k,v in done[-1].items() if k not in ['Proof']},AvailableRAM=available())
 for key,level in levels.items():
  l=int(key);records=sorted((r for r in done if r['Level']==l),key=lambda r:r['Component']);basis=[]
  for rec in records:
   with gzip.open(SCRATCH/rec['Path'],'rt') as f:part=json.load(f)
   basis.extend(J.parse(row) for row in part['Rows'])
  pivots={min(row) for row in basis};assert len(pivots)==len(basis);order=level['OriginalCoordinateOrder'];free=[i for i in range(len(order)) if i not in pivots];target_pos={t:order.index(t) for t in [0,26,426]};target_relations={str(t):J.serial(next(r for r in basis if min(r)==i)) for t,i in target_pos.items() if i in pivots};assert target_pos[0] not in pivots,'Normalization would be forced by the selected homogeneous equations'
  chart={order[i]:[[order[i],['1','0']]] for i in free}
  for row in basis:
   i=min(row);assert row[i]==J.ONE;assert all(j==i or j in free for j in row)
   chart[order[i]]=[[order[j],[str(-q[0]),str(-q[1])]] for j,q in sorted(row.items()) if j!=i]
  path=SCRATCH/('level-%d-affine-chart-before-scalar-fixings.json.gz'%l)
  with gzip.open(path,'wt',compresslevel=1) as f:json.dump(dict(Passed=True,Level=l,RawFreeCoordinates=[order[i] for i in free],RawCoordinateExpressions=chart,OriginalCoordinateOrder=order,ExactRank=len(basis),AllSelectedOriginalRowsReplayedExactly=True,NormalizationAndRadiusNotYetSpecialized=True,ProtectedTargetRelations=target_relations,NoHigherLevelEqualityEliminationUsed=True),f,separators=(',',':'))
  level.update(ExactRank=len(basis),HomogeneousFreeCoordinates=len(free),FixedRadiusFreeVariables=(len(free)-2 if target_pos[426] in free else None),NormalizationFree=True,RadiusFree=target_pos[426] in free,KFree=target_pos[26] in free,ProtectedTargetRelations=target_relations,ChartPath=path.name,ChartSHA256=sha(path),AllSelectedOriginalRowsReplayedExactly=True);level.pop('OriginalCoordinateOrder');level.pop('GramVisibleRawCoordinates')
 result=dict(Passed=True,Stage='independent-exact-low-level-elimination-and-all-selected-row-replay-complete',Levels=levels,SourceWholeEquationsSHA256=receipt['ExtractionSHA256'],SourceRawGramSHA256=greceipt['ExtractionSHA256'],NoHigherLevelAffineChartInherited=True,NoFullFiniteNConstraintCompletenessClaim=True,NativeSDPReady=False,Level10JobsUnchanged=True,Seconds=time.monotonic()-START)
 save(SCRATCH/'extraction.json',result);files=[dict(Path=str(p.relative_to(SCRATCH)),SHA256=sha(p),Bytes=p.stat().st_size) for p in sorted(SCRATCH.rglob('*')) if p.is_file()];save(SCRATCH/'archive-members.json',dict(Passed=True,Files=files));archive=SCRATCH.with_suffix('.tar.gz')
 with tarfile.open(archive,'w:gz',compresslevel=1) as tf:
  for p in sorted(SCRATCH.rglob('*')):
   if p.is_file():tf.add(p,arcname=str(p.relative_to(SCRATCH)),recursive=False)
 with archive.open('rb') as f:
  offset=0
  for data in iter(lambda:f.read(128*1024),b''):
   emit('archive-chunk',Offset=offset,Data=base64.b64encode(data).decode('ascii'),SHA256=hashlib.sha256(data).hexdigest());offset+=len(data)
 emit('lower-exact-complete',Passed=True,ArchiveSHA256=sha(archive),ArchiveBytes=archive.stat().st_size,FileCount=len(files)+1,Levels=levels,NativeSDPReady=False)
if __name__=='__main__':
 try:main()
 except BaseException:emit('lower-exact-error',Passed=False,Error=traceback.format_exc(),NoScientificJobStopped=True);raise
