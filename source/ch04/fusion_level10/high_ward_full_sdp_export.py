"""Export assigned physical cones from a fully certified Ward affine chart.

Large files remain on compute scratch; only checked manifests are relayed.
Each block is partitioned exactly by its upper-triangle row index.
"""
import gzip,hashlib,json,multiprocessing,os,random,shutil,sys,time
from contextlib import ExitStack
from functools import lru_cache
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
try:from .high_ward_partial_export_plan import owns,coordinate_hash
except ImportError:from high_ward_partial_export_plan import owns,coordinate_hash
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic();CHART=None;Q=None;REC=None;DERIVATIVE={};BASE=None;POINTS=[];WEIGHTS=[];PARTS=1;BLOCKDIR=None;KEPT=[];WORKERS=1
DIRECT=False  # Complete-model export always certifies every cone kernel.
def read(p):
 with (gzip.open(p,'rt') if str(p).endswith('.gz') else Path(p).open()) as f:return json.load(f)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for block in iter(lambda:f.read(4*1024**2),b''):h.update(block)
 return h.hexdigest()
def save(path,data):
 path=Path(path);tmp=path.with_name(path.name+'.tmp-'+str(os.getpid()));tmp.write_text(json.dumps(data,separators=(',',':')));tmp.replace(path)
def progress(stage,**d):save(S/'progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def part_progress(part,stage,**d):save(BLOCKDIR/('part-'+str(part)+'-progress.json'),dict(Stage=stage,Part=part,Block=REC['BlockIndex'],Seconds=time.monotonic()-START,**d))
def substitute_part(part):
 from flint import ctx
 from high_ward_partial_pencil import array_items
 ctx.threads=max(1,WORKERS//PARTS);order=REC['SolverOrder'];symbolic=BLOCKDIR/('symbolic-'+str(part)+'.jsonl.gz')
 coords=[];generic=[];seen=set();batch=[];positions=[];checks=0
 with gzip.open(symbolic,'wt',compresslevel=1) as stream:
  def flush():
   nonlocal checks
   transformed=CHART.substitute_batch(batch,BASE)
   for (original,param),row in zip(batch,transformed):
    if not DIRECT and checks<4:assert row==CHART.substitute(original,param,BASE);checks+=1
   for (i,j),row in zip(positions,transformed):
    assert all(0<=k<=CHART.radius for k in row)
    stream.write(json.dumps([i,j,[[k,Q.serial(q)] for k,q in sorted(row.items())]],separators=(',',':'))+'\n')
    if not DIRECT:
     value=Q.ZERO
     for k,q in row.items():
      if k not in (0,CHART.radius):value=Q.add(value,Q.scale(q,WEIGHTS[k]))
     constants=[Q.add(row.get(0,Q.ZERO),Q.scale(row.get(CHART.radius,Q.ZERO),p['Radius'])) for p in POINTS]
     generic.append([i,j]+[Q.serial(Q.add(value,c)) for c in constants])
    coords.append((i,j))
   part_progress(part,'exact-affine-substitution',Entries=len(coords),IndependentEntryChecks=checks)
   batch.clear();positions.clear()
  for i,j,original in array_items(REC['ExactPath'],'Entries'):
   assert 0<=i<=j<order and (i,j) not in seen;seen.add((i,j))
   if not owns(i,part,PARTS):continue
   positions.append((i,j));batch.append((original,DERIVATIVE.get((i,j),Q.ZERO)))
   if len(batch)==32:flush()
  for (i,j),q in DERIVATIVE.items():
   if (i,j) in seen:continue
   assert 0<=i<=j<order
   if owns(i,part,PARTS):
    positions.append((i,j));batch.append(([],q))
    if len(batch)==32:flush()
  if batch:flush()
 expected=seen|set(DERIVATIVE)
 path=BLOCKDIR/('generic-'+str(part)+'.json')
 save(path,dict(Passed=True,Part=part,Parts=PARTS,Coordinates=[list(x) for x in coords],Entries=generic,
  ExpectedCoverageSHA256=coordinate_hash(expected),ExpectedEntries=len(expected),SymbolicPath=str(symbolic),SymbolicSHA256=sha(symbolic),
  IndependentEntryChecks=checks))
 return dict(Part=part,Manifest=str(path),ManifestSHA256=sha(path))
def numeric_part(part):
 from flint import arb,ctx
 ctx.threads=max(1,WORKERS//PARTS);ctx.prec=1536;roots={};counts=[0]*len(POINTS);paths=[]
 @lru_cache(maxsize=200000)
 def decimal(q):
  if q==Q.ZERO:return '0'
  old=ctx.prec
  try:
   while True:
    if ctx.prec not in roots:roots[ctx.prec]=arb(2).sqrt()
    v=arb(q[0])+roots[ctx.prec]*arb(q[1]);text=v.str(260,radius=False)
    accuracy=getattr(v,'rel_accuracy_bits',None)
    if (DIRECT and accuracy is not None and accuracy()>=900) or ((not DIRECT or accuracy is None) and not v.contains(0) and (v-arb(text)).abs_upper()<abs(v).abs_upper()*arb('1e-250')):return text
    ctx.prec*=2;assert ctx.prec<=32768,'Coefficient accuracy certificate incomplete'
  finally:ctx.prec=old
 with ExitStack() as stack:
  exact=[];native=[];maps=[]
  for pi,p in enumerate(POINTS):
   tag=p['Text'].replace('.','p');ep=BLOCKDIR/(tag+'-'+str(part)+'.exact.jsonl.gz');np=BLOCKDIR/(tag+'-'+str(part)+'.dat-s.gz')
   paths.append((ep,np));exact.append(stack.enter_context(gzip.open(ep,'wt',compresslevel=1)))
   native.append(stack.enter_context(gzip.open(np,'wt',compresslevel=1)));maps.append({j:i for i,j in enumerate(KEPT[pi])})
  source=BLOCKDIR/('symbolic-'+str(part)+'.jsonl.gz');done=0
  with gzip.open(source,'rt') as stream:
   for line in stream:
    i,j,raw=json.loads(line);row={k:Q.parse(q) for k,q in raw};active=[]
    variables=[[k,q] for k,q in raw if 1<=k<=CHART.variables]
    for pi,p in enumerate(POINTS):
     if i not in maps[pi] or j not in maps[pi]:continue
     ni,nj=maps[pi][i],maps[pi][j];constant=Q.add(row.get(0,Q.ZERO),Q.scale(row.get(CHART.radius,Q.ZERO),p['Radius']))
     values=([[0,Q.serial(constant)]] if constant!=Q.ZERO else [])+variables
     exact[pi].write(json.dumps([ni,nj,values],separators=(',',':'))+'\n');active.append((pi,ni,nj))
     if constant!=Q.ZERO:native[pi].write('%d %d %d %d %s\n'%(0,REC['BlockIndex']+1,ni+1,nj+1,decimal(Q.neg(constant))));counts[pi]+=1
    for k,q in (variables if active else []):
     text=decimal(row[k])
     for pi,ni,nj in active:native[pi].write('%d %d %d %d %s\n'%(k,REC['BlockIndex']+1,ni+1,nj+1,text));counts[pi]+=1
    done+=1
    if done%32==0:part_progress(part,'writing-both-point-inputs',Entries=done,NativeRecords=counts)
 results=[]
 for pi,(ep,np) in enumerate(paths):results.append(dict(Point=POINTS[pi]['Text'],Part=part,ExactCachePath=str(ep),NativeCachePath=str(np),
  ExactSHA256=sha(ep),NativeSHA256=sha(np),ExactBytes=ep.stat().st_size,NativeBytes=np.stat().st_size,NativeRecords=counts[pi]))
 save(BLOCKDIR/('numeric-'+str(part)+'-result.json'),dict(Passed=True,Parts=results,VariableCoefficientsConvertedOnceForBothPoints=True))
 return results
def run_parts(function,parts):
 from flint import ctx
 ctx.threads=1
 if parts==1:return [function(0)]
 with multiprocessing.get_context('fork').Pool(parts) as pool:return list(pool.imap_unordered(function,range(parts)))
def main():
 global CHART,Q,REC,DERIVATIVE,BASE,POINTS,WEIGHTS,PARTS,BLOCKDIR,KEPT,WORKERS
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import fmpq,ctx
 from high_ward_partial_pencil import AffineChart,Quadratic,array_items,common_kernel
 from high_ward_partial_sdp_export import scalar_field
 cfg=read(HERE/'general-task.json');WORKERS=int(os.environ.get('SLURM_CPUS_PER_TASK','1'));ctx.prec=1536;ctx.threads=1;Q=Quadratic(fmpq)
 folder=Path(cfg['ChartDirectory']);receipt=read(folder/'result.json');chartpath=folder/cfg.get('ChartFilename','full-affine-chart.json')
 jointpath=Path(cfg['JointCertificatePath']);assert sha(jointpath)==cfg['JointCertificateSHA256'];joint=read(jointpath)
 assert joint['Passed'] and joint['AllOriginalRowsReplayedExactly'] and joint['All20946TopSourceIndicesPresent']
 assert joint['NormalizationAndRadiusIndependent'],'Radius-only constraints need a point-specific chart'
 assert not joint['Legacy196RowsIncluded']
 source_rank=joint['CertifiedPhysicalEqualityRank'];joint_sha=sha(jointpath)
 assert receipt['Passed'] and receipt['SourceEqualityRank']==source_rank and receipt['JointCertificateSHA256']==joint_sha
 assert receipt['AllInputEqualitiesCertifiedByExactSpan'] and receipt['ExactCoordinateCompositionVerified']
 assert receipt['OriginalPhysicalVariables']==5338 and receipt['Variables']==5338-(source_rank-1312)
 assert sha(chartpath)==receipt['AffineChartSHA256'];progress('loading-certified-full-Ward-chart',AssignedBlocks=cfg['Blocks'])
 free=scalar_field(chartpath,'FreeOldVariables');CHART=AffineChart(5338,free,array_items(chartpath,'PivotRows'),scalar_field(chartpath,'ConstantColumn',True),scalar_field(chartpath,'RadiusColumn',True),Q)
 assert CHART.variables==receipt['Variables'] and len(CHART.pivots)==5338-CHART.variables
 modelpath=Path(scalar_field(chartpath,'SharedPointModelPath',True));assert sha(modelpath)==scalar_field(chartpath,'SharedPointModelSHA256',True)
 shared=read(modelpath);assert shared['Passed'] and len(shared['Blocks'])==348 and shared['PhysicalVariables']==5338
 assert shared['AllVariableCoefficientsReusable'] and shared['RequiresPromotionForOtherX2']==0
 records={r['BlockIndex']:r for r in shared['Blocks']};assert len(records)==348 and set(cfg['Blocks'])<=set(records)
 BASE=fmpq(shared['BaselineR2']);assert str(BASE)=='243/20'
 import re
 from fractions import Fraction
 specifications=cfg.get('Points',[dict(Text='0.375',Objective='minimize K'),dict(Text='1.5',Objective='moment feasibility')])
 assert specifications and all(re.fullmatch(r'[0-9]+(?:\.[0-9]+)?',p['Text']) for p in specifications)
 assert all(p['Objective'] in ['minimize K','moment feasibility'] for p in specifications),'Other objectives require their exact chart composition first'
 POINTS=[dict(Text=p['Text'],Radius=27*fmpq(str(Fraction(p['Text']))),Objective=p['Objective']) for p in specifications]
 for p in POINTS:
  objective=CHART.at_point(CHART.replacement[1],p['Radius']) if p['Objective']=='minimize K' else {}
  save(S/('objective-'+p['Text'].replace('.','p')+'.json'),dict(Point=p['Text'],Objective=p['Objective'],PrecisionBits=512,Variables=CHART.variables,
   Coefficients=[[k,Q.serial(q)] for k,q in sorted(objective.items())],EliminatedKCorrectlyReexpressed=(1 not in free),PhysicalKExactlyExpressed=True,NoAuxiliaryTauOrTraceCap=True))
 total_input=sum(Path(records[i]['ExactPath']).stat().st_size for i in cfg['Blocks'])
 assert shutil.disk_usage(S).free>max(32*1024**3,12*total_input+4*1024**3),'Insufficient scratch space for assigned block group'
 CHART.prepare_batches();completed=[]
 for bi in cfg['Blocks']:
  REC=records[bi];BLOCKDIR=S/('block-'+str(bi).zfill(3));BLOCKDIR.mkdir(exist_ok=True)
  existing=BLOCKDIR/'result.json'
  if existing.is_file():
   old=read(existing);assert old['Passed'] and old['ChartSHA256']==receipt['AffineChartSHA256'] and old['JointCertificateSHA256']==joint_sha;assert [p['Point'] for p in old['Points']]==[p['Text'] for p in POINTS];completed.append(old);continue
  progress('verifying-block-source',Block=bi,Order=REC['SolverOrder'],CompletedBlocks=len(completed),Assigned=len(cfg['Blocks']))
  if not DIRECT:assert sha(REC['ExactPath'])==REC['ExactSHA256'] and sha(REC['R2ParameterPath'])==REC['R2ParameterSHA256']
  DERIVATIVE={tuple(x[:2]):Q.parse(x[2]) for x in read(REC['R2ParameterPath'])['Entries']}
  PARTS=min(4,max(1,WORKERS//4)) if REC['SolverOrder']>=80 else min(2,max(1,WORKERS//4)) if REC['SolverOrder']>=40 else 1
  seed=7216142+bi*17;rng=random.Random(seed);WEIGHTS=[fmpq(1)]+[fmpq(rng.randrange(1,48)) for _ in range(CHART.variables)]
  progress('parallel-exact-cone-substitution',Block=bi,Parts=PARTS,CPUs=WORKERS,CompletedBlocks=len(completed),Assigned=len(cfg['Blocks']))
  pieces=run_parts(substitute_part,PARTS);coverage=set();generic=[[[Q.ZERO]*REC['SolverOrder'] for _ in range(REC['SolverOrder'])] for _ in POINTS];checks=0;expected=None
  for piece in pieces:
   assert sha(piece['Manifest'])==piece['ManifestSHA256'];meta=read(piece['Manifest']);assert meta['Passed']
   expected=expected or meta['ExpectedCoverageSHA256'];assert expected==meta['ExpectedCoverageSHA256'];checks+=meta['IndependentEntryChecks']
   own={tuple(x) for x in meta['Coordinates']};assert not coverage.intersection(own);coverage.update(own)
   for record in meta['Entries']:
    i,j=record[:2]
    for pi,q in enumerate(record[2:]):generic[pi][i][j]=Q.parse(q);generic[pi][j][i]=Q.parse(q)
  assert coordinate_hash(coverage)==expected
  KEPT=[];kernels=[]
  for pi,p in enumerate(POINTS):
   if DIRECT:
    kept=list(range(REC['SolverOrder']));KEPT.append(kept)
    kernels.append(dict(Point=p['Text'],ReducedOrder=len(kept),CommonKernelDimension=None,
     CommonKernelRecheckPerformed=False,OriginalPSDConeRetained=True));continue
   def entries():
    for part in range(PARTS):
     with gzip.open(BLOCKDIR/('symbolic-'+str(part)+'.jsonl.gz'),'rt') as stream:
      for line in stream:
       i,j,raw=json.loads(line);yield i,j,CHART.at_point({k:Q.parse(q) for k,q in raw},p['Radius'])
   ctx.threads=WORKERS;columns,kept,proof=common_kernel(REC['SolverOrder'],entries,Q,CHART.variables,seed,initial_matrix=generic[pi]);KEPT.append(kept)
   kp=BLOCKDIR/('kernel-'+p['Text'].replace('.','p')+'.json')
   save(kp,dict(**proof,Point=p['Text'],Block=bi,OriginalOrder=REC['SolverOrder'],ReducedOrder=len(kept),RetainedIndices=kept,
    KernelColumns=[[Q.serial(q) for q in col] for col in columns],ExactChartSHA256=receipt['AffineChartSHA256']))
   kernels.append(dict(Point=p['Text'],ReducedOrder=len(kept),CommonKernelDimension=len(columns),KernelProofPath=str(kp),KernelProofSHA256=sha(kp),IdenticallyZeroConeExactlyCertified=(len(kept)==0)))
  progress('parallel-two-point-native-export',Block=bi,Parts=PARTS,CompletedBlocks=len(completed),Assigned=len(cfg['Blocks']))
  numeric=run_parts(numeric_part,PARTS);point_results=[]
  for pi,p in enumerate(POINTS):
   files=sorted([row for result in numeric for row in result if row['Point']==p['Text']],key=lambda row:row['Part']);assert len(files)==PARTS
   point_results.append(dict(**kernels[pi],Files=files,NativeRecords=sum(row['NativeRecords'] for row in files)))
  result=dict(Passed=True,BlockIndex=bi,OriginalOrder=REC['SolverOrder'],ChartSHA256=receipt['AffineChartSHA256'],SourceExactSHA256=REC['ExactSHA256'],
   Parts=PARTS,CoverageSHA256=expected,Entries=len(coverage),NativeBatchSubstitutionChecks=checks,Points=point_results,
   SourceEqualityRank=source_rank,JointCertificateSHA256=joint_sha,PhysicalVariables=CHART.variables,PrecisionBits=512,NumericDigits=260,RelativeRoundingBound='1e-250',
   SDPAConstantSign='negative physical constant coefficient',NoAuxiliaryTauOrTraceCap=True,Node=os.uname().nodename,
   DirectExport=DIRECT,CommonKernelRecheckPerformed=not DIRECT,IndependentEntryChecksPerformed=not DIRECT)
  save(existing,result);completed.append(result)
  print(json.dumps(dict(Type='block-exported',BlockIndex=bi,Result=result),separators=(',',':')),flush=True)
  progress('block-export-verified',Block=bi,CompletedBlocks=len(completed),Assigned=len(cfg['Blocks']),RemainingBlocks=[x for x in cfg['Blocks'] if x not in {r['BlockIndex'] for r in completed}])
 save(S/'result.json',dict(Passed=True,FullExportShard=True,Shard=cfg['Shard'],AssignedBlocks=cfg['Blocks'],CompletedBlocks=[r['BlockIndex'] for r in completed],
  Blocks=completed,ChartSHA256=receipt['AffineChartSHA256'],SourceEqualityRank=source_rank,JointCertificateSHA256=joint_sha,PhysicalVariables=CHART.variables,Points=[p['Text'] for p in POINTS],PrecisionBits=512,
  TotalPhysicalCones=348,CompletePSDExport=False,NumericSolverStarted=False,LargeDataRetainedOnComputeScratch=True,Node=os.uname().nodename,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
