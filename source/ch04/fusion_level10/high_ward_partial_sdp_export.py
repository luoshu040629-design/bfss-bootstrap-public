"""Validate partial-SDP substitution on the largest cone at both pilot points.

Large coefficient streams stay on node-local storage. This canary does not
claim either complete SDP export or a numerical optimization result.
"""
import gzip,hashlib,json,os,random,re,shutil,sys,time
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(p):
 if str(p).endswith('.gz'):
  with gzip.open(p,'rt') as stream:return json.load(stream)
 return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
 return h.hexdigest()
def save(n,d):
 p=S/n;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def scalar_field(path,key,tail=False):
 with Path(path).open('rb') as f:
  if tail:f.seek(max(0,Path(path).stat().st_size-4*1024**2))
  text=f.read(4*1024**2 if tail else 131072).decode(errors='replace')
 matches=list(re.finditer('"'+re.escape(key)+'"'+r'\s*:',text));assert matches,key
 match=matches[-1] if tail else matches[0];return json.JSONDecoder().raw_decode(text[match.end():].lstrip())[0]
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import fmpq,ctx,arb
 from high_ward_partial_pencil import AffineChart,Quadratic,array_items,common_kernel
 ctx.prec=1536;ctx.threads=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);Q=Quadratic(fmpq)
 folder=H/'general-partial-sdp-prepare-v1-complete';receipt=read(folder/'result.json');chartpath=folder/'partial-affine-chart.json'
 assert receipt['Passed'] and receipt['SourceEqualityRank']==2622
 progress('checking-partial-chart-hash-and-streaming-pivots',ChartBytes=chartpath.stat().st_size)
 assert sha(chartpath)==receipt['AffineChartSHA256'];free=scalar_field(chartpath,'FreeOldVariables')
 chart=AffineChart(5338,free,array_items(chartpath,'PivotRows'),scalar_field(chartpath,'ConstantColumn',True),scalar_field(chartpath,'RadiusColumn',True),Q)
 assert chart.variables==4028 and len(chart.pivots)==1310
 modelpath=Path(scalar_field(chartpath,'SharedPointModelPath',True));assert sha(modelpath)==scalar_field(chartpath,'SharedPointModelSHA256',True)
 shared=read(modelpath);assert shared['Passed'] and shared['AllVariableCoefficientsReusable'] and shared['RequiresPromotionForOtherX2']==0
 assert shared['PhysicalVariables']==5338 and len(shared['Blocks'])==348
 rec=max(shared['Blocks'],key=lambda b:b['SolverOrder']);bi=rec['BlockIndex'];order=rec['SolverOrder'];assert order==188
 source=Path(rec['ExactPath']);parameter=Path(rec['R2ParameterPath']);assert shutil.disk_usage(S).free>24*1024**3
 progress('checking-largest-cone-input-streams',Block=bi,Order=order,CompressedInputBytes=source.stat().st_size)
 assert sha(source)==rec['ExactSHA256'] and sha(parameter)==rec['R2ParameterSHA256']
 derivative={tuple(x[:2]):Q.parse(x[2]) for x in read(parameter)['Entries']}
 baseline=fmpq(shared['BaselineR2']);assert str(baseline)=='243/20'
 points=[dict(Text='0.375',Radius=fmpq(81,8),Objective='minimize K'),dict(Text='1.5',Radius=fmpq(81,2),Objective='moment feasibility')]
 seeds=[7216142,7217142];weights=[];generic=[]
 for seed in seeds:
  rng=random.Random(seed);weights.append([fmpq(1)]+[fmpq(rng.randrange(1,48)) for _ in range(chart.variables)])
  generic.append([[Q.ZERO]*order for _ in range(order)])
 progress('compiling-exact-quadratic-chart-matrix-products',PivotRows=1310,Variables=4028)
 chart.prepare_batches();symbolic=S/'largest-cone-symbolic.jsonl.gz';batch=[];coordinates=[];count=0;checks=0;seen=set()
 with gzip.open(symbolic,'wt',compresslevel=1) as stream:
  def flush():
   nonlocal count,checks
   transformed=chart.substitute_batch(batch,baseline)
   for (original,param),row in zip(batch,transformed):
    if checks<4:assert row==chart.substitute(original,param,baseline),'Native batched substitution differs from the independent scalar implementation';checks+=1
   for (i,j),row in zip(coordinates,transformed):
    stream.write(json.dumps([i,j,[[k,Q.serial(q)] for k,q in sorted(row.items())]],separators=(',',':'))+'\n')
    for pi,point in enumerate(points):
     fixed=chart.at_point(row,point['Radius']);value=Q.ZERO
     for k,q in fixed.items():value=Q.add(value,Q.scale(q,weights[pi][k]))
     generic[pi][i][j]=value;generic[pi][j][i]=value
    count+=1
   progress('substituting-largest-PSD-cone-in-native-rational-batches',Block=bi,Entries=count,IndependentEntryChecks=checks)
   batch.clear();coordinates.clear()
  for i,j,original in array_items(source,'Entries'):
   assert 0<=i<=j<order and (i,j) not in seen;seen.add((i,j));coordinates.append((i,j));batch.append((original,derivative.get((i,j),Q.ZERO)))
   if len(batch)==32:flush()
  for (i,j),q in derivative.items():
   if (i,j) not in seen:
    assert 0<=i<=j<order;coordinates.append((i,j));batch.append(([],q))
    if len(batch)==32:flush()
  if batch:flush()
 results=[]
 for pi,point in enumerate(points):
  radius=point['Radius']
  def entries():
   with gzip.open(symbolic,'rt') as stream:
    for line in stream:
     i,j,raw=json.loads(line);row={k:Q.parse(q) for k,q in raw};yield i,j,chart.at_point(row,radius)
  progress('certifying-new-common-kernel-on-largest-cone',Point=point['Text'],Block=bi)
  columns,kept,proof=common_kernel(order,entries,Q,chart.variables,seeds[pi],initial_matrix=generic[pi])
  tag=point['Text'].replace('.','p');kernelpath='kernel-'+tag+'.json'
  save(kernelpath,dict(**proof,Point=point['Text'],Block=bi,OriginalOrder=order,ReducedOrder=len(kept),RetainedIndices=kept,
   KernelColumns=[[Q.serial(q) for q in col] for col in columns],ExactChartSHA256=sha(chartpath)))
  objective=chart.at_point(chart.replacement[1],radius) if point['Objective']=='minimize K' else {}
  save('objective-'+tag+'.json',dict(Point=point['Text'],Objective=point['Objective'],OldPhysicalKIndex=1,
   NewVariables=chart.variables,Coefficients=[[k,Q.serial(q)] for k,q in sorted(objective.items())],
   EliminatedKCorrectlyReexpressed=1 not in free,NoAuxiliaryTauOrTraceCap=True))
  index={j:i for i,j in enumerate(kept)};exact=S/('pencil-'+tag+'.jsonl.gz');native=S/('pencil-'+tag+'.dat-s.gz');records=0
  roots={}
  @lru_cache(maxsize=200000)
  def decimal(q):
   if q==Q.ZERO:return '0'
   old=ctx.prec
   try:
    while True:
     if ctx.prec not in roots:roots[ctx.prec]=arb(2).sqrt()
     v=arb(q[0])+(roots[ctx.prec]*arb(q[1]) if q[1] else arb(0));text=v.str(260,radius=False)
     if not v.contains(0) and (v-arb(text)).abs_upper()<abs(v).abs_upper()*arb('1e-250'):return text
     ctx.prec*=2;assert ctx.prec<=32768,'Coefficient requires more decimal precision'
   finally:ctx.prec=old
  with gzip.open(exact,'wt',compresslevel=1) as out,gzip.open(native,'wt',compresslevel=1) as numeric:
   for i,j,row in entries():
    if i not in index or j not in index:continue
    ni,nj=index[i],index[j];out.write(json.dumps([ni,nj,[[k,Q.serial(q)] for k,q in sorted(row.items())]],separators=(',',':'))+'\n')
    for k,q in sorted(row.items()):numeric.write('%d %d %d %d %s\n'%(k,bi+1,ni+1,nj+1,decimal(Q.neg(q) if k==0 else q)));records+=1
  results.append(dict(Point=point['Text'],Block=bi,OriginalOrder=order,ReducedOrder=len(kept),CommonKernelDimension=len(columns),
   KernelProof=kernelpath,ExactCachePath=str(exact),NativeCachePath=str(native),ExactSHA256=sha(exact),NativeSHA256=sha(native),
   NativeRecords=records,SDPAConstantSign='negative physical constant coefficient',NoTauOrTraceCap=True))
 save('result.json',dict(Passed=True,CanaryOnly=True,SourceEqualityRank=2622,PhysicalVariables=4028,
  LargestPhysicalBlock=bi,OriginalOrder=order,Points=results,NativeBatchSubstitutionChecks=checks,
  BaselinePhysicalVariables=5338,CompletePSDExport=False,TotalPhysicalCones=348,ExportedCones=1,
  SolverStarted=False,NewSDPStarted=False,NumericalBoundCertified=False,Node=os.uname().nodename,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
