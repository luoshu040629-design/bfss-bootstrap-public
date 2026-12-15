"""Export all assigned physical cones directly from a certified raw-visible chart.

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
START=time.monotonic();CHART=None;Q=None;REC=None;DERIVATIVE={};BASE=None;POINTS=[];WEIGHTS=[];PARTS=1;BLOCKDIR=None;KEPT=[];WORKERS=1;FRAME=None
DIRECT=False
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
 from high_ward_raw_pencil import packets
 ctx.threads=max(1,WORKERS//PARTS);order=REC['SolverOrder'];symbolic=BLOCKDIR/('symbolic-'+str(part)+'.jsonl.gz')
 coords=[];generic=[];seen=set();batch=[];positions=[];source_all=set();source_checked=set();imag_checks=0
 with gzip.open(symbolic,'wt',compresslevel=1) as stream:
  def flush():
   nonlocal imag_checks
   transformed=CHART.substitute_batch(batch,BASE)
   for (kind,i,j),row in zip(positions,transformed):
    assert all(0<=k<=CHART.radius for k in row)
    if kind=='imaginary-zero':
     assert not row,'A supposedly real block has a nonzero symbolic imaginary coefficient';imag_checks+=1;continue
    stream.write(json.dumps([i,j,[[k,Q.serial(q)] for k,q in sorted(row.items())]],separators=(',',':'))+'\n')
    value=Q.ZERO
    for k,q in row.items():
     if k not in (0,CHART.radius):value=Q.add(value,Q.scale(q,WEIGHTS[k]))
    constants=[Q.add(row.get(0,Q.ZERO),Q.scale(row.get(CHART.radius,Q.ZERO),p['Radius'])) for p in POINTS]
    generic.append([i,j]+[Q.serial(Q.add(value,c)) for c in constants]);coords.append((i,j))
   part_progress(part,'exact-raw-Gram-pullback',Entries=len(coords),GaugeInvariantForms=len(source_checked),ImaginaryZeroChecks=imag_checks)
   batch.clear();positions.clear()
  for packet in packets(REC,FRAME,part,PARTS):
   source_all.add(packet['SourceKey'])
   for kind,i,j,sign in packet['Targets']:
    if kind=='entry':
     assert 0<=i<=j<order and (i,j) not in seen;seen.add((i,j))
   if not packet['Owned']:continue
   assert packet['BothGaugeActionsExactlyZero'];source_checked.add(packet['SourceKey'])
   for kind,i,j,sign in packet['Owned']:
    original=packet['Original'];parameter=packet['Parameter']
    if sign<0:original=[[k,Q.serial(Q.neg(Q.parse(q)))] for k,q in original];parameter=Q.neg(parameter)
    batch.append((original,parameter));positions.append((kind,i,j))
    if len(batch)==32:flush()
  if batch:flush()
 path=BLOCKDIR/('generic-'+str(part)+'.json')
 save(path,dict(Passed=True,Part=part,Parts=PARTS,Coordinates=[list(x) for x in coords],Entries=generic,
  ExpectedCoverageSHA256=coordinate_hash(seen),ExpectedEntries=len(seen),SymbolicPath=str(symbolic),SymbolicSHA256=sha(symbolic),
  ExpectedSourceFormsSHA256=coordinate_hash(source_all),CheckedSourceForms=sorted(source_checked),SourceForms=len(source_all),
  ImaginaryZeroChecks=imag_checks,IndependentEntryChecks=0,NativeBatchedBackendReused=True))
 return dict(Part=part,Manifest=str(path),ManifestSHA256=sha(path))

def numeric_part(part):
 from flint import arb,ctx
 ctx.threads=max(1,WORKERS//PARTS);ctx.prec=1536;roots={};counts=[0,0];paths=[]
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
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 global CHART,Q,REC,DERIVATIVE,BASE,POINTS,WEIGHTS,PARTS,BLOCKDIR,KEPT,WORKERS,FRAME
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import fmpq,ctx
 from high_ward_partial_pencil import array_items,common_kernel
 from high_ward_active_pencil import ActiveAffineChart as AffineChart,NativeQuadratic as Quadratic
 from high_ward_raw_pencil import RawFrame
 cfg=read(Path(os.environ['WARD_TASK_CONFIG']));WORKERS=int(os.environ.get('SLURM_CPUS_PER_TASK','1'));ctx.prec=1536;ctx.threads=1;Q=Quadratic(fmpq)
 folder=Path(cfg.get('ChartDirectory',str(H/'full-raw-chart-v1-complete')));receipt=read(folder/'result.json');chartpath=folder/'full-raw-affine-chart.json.gz'
 jointpath=Path(receipt['JointCertificatePath']);assert sha(jointpath)==receipt['JointCertificateSHA256'];joint=read(jointpath)
 assert joint['Passed'] and joint['AllOriginalRowsReplayedExactly'] and not joint['Legacy196RowsIncluded']
 assert receipt['Passed'] and receipt['AllInputEqualitiesCertifiedByExactSpan'] and receipt['ExactCoordinateCompositionVerified']
 assert receipt['OriginalPhysicalVariables']==6650 and receipt['SourceEqualityRank']==joint['CertifiedPhysicalEqualityRank']
 assert sha(chartpath)==receipt['AffineChartSHA256'];free=receipt['FreeOldVariables'];source_rank=receipt['SourceEqualityRank']
 progress('loading-certified-full-raw-chart',AssignedBlocks=cfg['Blocks'],Variables=receipt['Variables'])
 CHART=AffineChart(6650,free,array_items(chartpath,'PivotRows'),receipt['ConstantColumn'],receipt['RadiusColumn'],Q)
 assert CHART.variables==receipt['Variables'] and len(CHART.pivots)==source_rank and CHART.variables==6650-source_rank
 modelpath=R/'finite-norm-sdp-20261204/finite-form-strictness-v2/shared-point-model.json';shared=read(modelpath)
 assert shared['Passed'] and len(shared['Blocks'])==348 and shared['RequiresPromotionForOtherX2']==0
 finitepath=R/'finite-norm-sdp-20261204/config.json';finitecfg=read(finitepath);geometry={r['BlockIndex']:r for r in finitecfg['BlockRecords']}
 BASE=fmpq(shared['BaselineR2']);assert str(BASE)=='243/20'
 gauge0=read(H.parent/'finite-norm-sdp-20261204/finite-moment-coordinates.json');gauge1=read(R/'finite-norm-sdp-20261204/finite-ward-sdp-v1/chart.json')
 gauges=[{j:Q.parse(q) for j,q in raw} for raw in [gauge0['Direction'],gauge1['GaugeDirection']]]
 FRAME=RawFrame(Q,receipt['RawToOldCoordinates'],receipt['GaugePivotRawCoordinates'],gauges,BASE)
 records={}
 for oldrec in shared['Blocks']:
  rec=dict(oldrec);g=geometry[rec['BlockIndex']];assert g['OriginalBlockIndex']==rec['OriginalBlockIndex']
  retained=g['RetainedOrder'];assert rec['SolverOrder'] in [retained,2*retained]
  rec['RetainedOrder']=retained;rec['RawDiagonalPhases']=g['OldBlock']['ExactDiagonalPhase'] if g['IdentityProjection'] and g['OldBlock']['RealSymmetric'] else [0]*retained
  rawpath=R/'finite-norm-sdp-20261204/finite-form-strictness-v2/forms'/('%03d.json.gz'%rec['OriginalBlockIndex'])
  rec['RawFormsPath']=str(rawpath);rec['ExactPath']=str(rawpath);rec['ExactSHA256']=rec['RawSourceSHA256'];records[rec['BlockIndex']]=rec
 assert len(records)==348 and set(cfg['Blocks'])<=set(records)
 kproof=read(folder/'objective-K-symbolic.json');assert kproof['Passed'] and kproof['ChartSHA256']==receipt['AffineChartSHA256']
 ksymbolic={j:Q.parse(q) for j,q in kproof['Coefficients']}
 progress('loading-certified-full-raw-chart',AssignedBlocks=cfg['Blocks'],Variables=CHART.variables,SourceEqualityRank=source_rank)
 POINTS=[dict(Text='0.375',Radius=fmpq(81,8),Objective='minimize K'),dict(Text='1.5',Radius=fmpq(81,2),Objective='moment feasibility')]
 for p in POINTS:
  objective=CHART.at_point(ksymbolic,p['Radius']) if p['Objective']=='minimize K' else {}
  save(S/('objective-'+p['Text'].replace('.','p')+'.json'),dict(Point=p['Text'],Objective=p['Objective'],PrecisionBits=512,Variables=CHART.variables,
   Coefficients=[[k,Q.serial(q)] for k,q in sorted(objective.items())],PhysicalKExactlyReexpressed=True,OriginalRawKCoordinate=26,NoAuxiliaryTauOrTraceCap=True))
 total_input=sum(Path(records[i]['ExactPath']).stat().st_size for i in cfg['Blocks'])
 assert shutil.disk_usage(S).free>max(32*1024**3,12*total_input+4*1024**3),'Insufficient scratch space for assigned block group'
 CHART.prepare_batches();completed=[]
 for bi in cfg['Blocks']:
  REC=records[bi];BLOCKDIR=S/('block-'+str(bi).zfill(3));BLOCKDIR.mkdir(exist_ok=True)
  existing=BLOCKDIR/'result.json'
  if existing.is_file():
   old=read(existing);assert old['Passed'] and old['ChartSHA256']==receipt['AffineChartSHA256'];completed.append(old);continue
  progress('verifying-block-source',Block=bi,Order=REC['SolverOrder'],CompletedBlocks=len(completed),Assigned=len(cfg['Blocks']))
  assert sha(REC['RawFormsPath'])==REC['RawSourceSHA256']
  PARTS=min(4,max(1,WORKERS//4)) if REC['SolverOrder']>=80 else min(2,max(1,WORKERS//4)) if REC['SolverOrder']>=40 else 1
  seed=7216142+bi*17;rng=random.Random(seed);WEIGHTS=[fmpq(1)]+[fmpq(rng.randrange(1,48)) for _ in range(CHART.variables)]
  progress('parallel-exact-cone-substitution',Block=bi,Parts=PARTS,CPUs=WORKERS,CompletedBlocks=len(completed),Assigned=len(cfg['Blocks']))
  pieces=run_parts(substitute_part,PARTS);coverage=set();generic=[[[Q.ZERO]*REC['SolverOrder'] for _ in range(REC['SolverOrder'])] for _ in POINTS];checks=0;expected=None;expected_sources=None;source_coverage=set();imaginary_checks=0
  for piece in pieces:
   assert sha(piece['Manifest'])==piece['ManifestSHA256'];meta=read(piece['Manifest']);assert meta['Passed']
   expected=expected or meta['ExpectedCoverageSHA256'];assert expected==meta['ExpectedCoverageSHA256'];checks+=meta['IndependentEntryChecks']
   expected_sources=expected_sources or meta['ExpectedSourceFormsSHA256'];assert expected_sources==meta['ExpectedSourceFormsSHA256'];source_coverage.update(tuple(x) for x in meta['CheckedSourceForms']);imaginary_checks+=meta['ImaginaryZeroChecks']
   own={tuple(x) for x in meta['Coordinates']};assert not coverage.intersection(own);coverage.update(own)
   for i,j,a,b in meta['Entries']:
    for pi,q in enumerate([a,b]):generic[pi][i][j]=Q.parse(q);generic[pi][j][i]=Q.parse(q)
  assert coordinate_hash(coverage)==expected and coordinate_hash(source_coverage)==expected_sources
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
   kernels.append(dict(Point=p['Text'],ReducedOrder=len(kept),CommonKernelDimension=len(columns),KernelProofPath=str(kp),KernelProofSHA256=sha(kp)))
  progress('parallel-two-point-native-export',Block=bi,Parts=PARTS,CompletedBlocks=len(completed),Assigned=len(cfg['Blocks']))
  numeric=run_parts(numeric_part,PARTS);point_results=[]
  for pi,p in enumerate(POINTS):
   files=sorted([row for result in numeric for row in result if row['Point']==p['Text']],key=lambda row:row['Part']);assert len(files)==PARTS
   point_results.append(dict(**kernels[pi],Files=files,NativeRecords=sum(row['NativeRecords'] for row in files)))
  result=dict(Passed=True,BlockIndex=bi,OriginalOrder=REC['SolverOrder'],RawChartOldVariables=6650,AllRawFormsGaugeInvariant=True,ImaginaryAffineZeroChecks=imaginary_checks,ChartSHA256=receipt['AffineChartSHA256'],SourceExactSHA256=REC['ExactSHA256'],
   Parts=PARTS,CoverageSHA256=expected,Entries=len(coverage),NativeBatchSubstitutionChecks=checks,Points=point_results,
   SourceEqualityRank=source_rank,JointCertificateSHA256=receipt['JointCertificateSHA256'],PhysicalVariables=CHART.variables,PrecisionBits=512,NumericDigits=260,RelativeRoundingBound='1e-250',
   SDPAConstantSign='negative physical constant coefficient',NoAuxiliaryTauOrTraceCap=True,Node=os.uname().nodename,
   DirectExport=DIRECT,CommonKernelRecheckPerformed=not DIRECT,IndependentEntryChecksPerformed=False,NativeBatchedCompositionBackendReused=True)
  save(existing,result);completed.append(result)
  print(json.dumps(dict(Type='block-exported',BlockIndex=bi,Result=result),separators=(',',':')),flush=True)
  progress('block-export-verified',Block=bi,CompletedBlocks=len(completed),Assigned=len(cfg['Blocks']),RemainingBlocks=[x for x in cfg['Blocks'] if x not in {r['BlockIndex'] for r in completed}])
 save(S/'result.json',dict(Passed=True,FullExportShard=True,Shard=cfg['Shard'],AssignedBlocks=cfg['Blocks'],CompletedBlocks=[r['BlockIndex'] for r in completed],
  Blocks=completed,ChartSHA256=receipt['AffineChartSHA256'],SourceEqualityRank=source_rank,JointCertificateSHA256=receipt['JointCertificateSHA256'],PhysicalVariables=CHART.variables,Points=['0.375','1.5'],PrecisionBits=512,
  TotalPhysicalCones=348,CompletePSDExport=False,NumericSolverStarted=False,LargeDataRetainedOnComputeScratch=True,Node=os.uname().nodename,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
