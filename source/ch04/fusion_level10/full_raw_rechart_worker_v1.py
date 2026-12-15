"""Transform every assigned full cone; retain exact inputs and inverse identities."""
import gzip,json,multiprocessing,os,shutil,sys,traceback
from contextlib import ExitStack
from functools import lru_cache
from itertools import zip_longest
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
import full_raw_radius_family_worker_v1 as FETCH
from high_ward_gram_entry_chart_v1 import transform_rows,dyadic_upper_power
from high_ward_dual_repair_math_v1 import add,scale
from high_ward_active_pencil import NativeQuadratic
from flint import fmpq as F,fmpq_mat as M,arb,ctx
CFG=None;S=None;CHART=None;ANCHOR=None;POWERS=None;Q=NativeQuadratic(F)
sha=FETCH.sha;info=FETCH.info

def convert(block):
 ctx.prec=1536;ctx.threads=1;bi=block['BlockIndex'];n=block['Order'];folder=S/('block-%03d'%bi);folder.mkdir(exist_ok=True)
 receipt=folder/'result.json'
 if receipt.is_file():
  result=json.loads(receipt.read_text());assert result['Passed'] and result['CoordinateChartSHA256']==CFG['CoordinateChartSHA256'];return result
 assert shutil.disk_usage(S).free>12*1024**3
 diagonals={};results=[];coefficient_count=0;entry_count=0
 for part in block['Parts']:
  number=part['Part'];ap=FETCH.get(part['A'],'source-%d-%d-A.gz'%(bi,number));bp=FETCH.get(part['B'],'source-%d-%d-B.gz'%(bi,number))
  variables=folder/('part-%d.variables.exact.jsonl.gz'%number);constantpaths={p:folder/('part-%d.'%number+p.replace('.','p')+'.constants.exact.jsonl.gz') for p in ['0.375','1.5']}
  batch=[];positions=[];deltas=[];entries=0;records=0
  with ExitStack() as stack:
   vv=stack.enter_context(gzip.open(variables,'wt',compresslevel=1));cc={p:stack.enter_context(gzip.open(path,'wt',compresslevel=1)) for p,path in constantpaths.items()}
   def flush():
    nonlocal entries,records
    transformed=transform_rows(CHART,batch,ANCHOR,POWERS,F,M)
    for (i,j),row,difference in zip(positions,transformed,deltas):
     constant=row.get(0,Q.ZERO);pairs=[[k,Q.serial(q)] for k,q in sorted(row.items()) if k];records+=len(pairs)
     vv.write(json.dumps([i,j,pairs],separators=(',',':'))+'\n')
     for point,c0 in [('0.375',constant),('1.5',add(constant,difference))]:cc[point].write(json.dumps([i,j,Q.serial(c0)],separators=(',',':'))+'\n')
     if i==j:
      assert i not in diagonals and arb(constant[0])+arb(2).sqrt()*arb(constant[1])>0
      diagonals[i]=constant
     entries+=1
    batch.clear();positions.clear();deltas.clear()
    assert shutil.disk_usage(S).free>8*1024**3
   aa=stack.enter_context(gzip.open(ap,'rt'));bb=stack.enter_context(gzip.open(bp,'rt'))
   for la,lb in zip_longest(aa,bb):
    assert la is not None and lb is not None
    ia,ja,ra=json.loads(la);ib,jb,rb=json.loads(lb);assert (ia,ja)==(ib,jb) and 0<=ia<=ja<n
    a={k:Q.parse(q) for k,q in ra};b={k:Q.parse(q) for k,q in rb};assert {k:v for k,v in a.items() if k}=={k:v for k,v in b.items() if k}
    batch.append(a);positions.append((ia,ja));deltas.append(add(b.get(0,Q.ZERO),Q.neg(a.get(0,Q.ZERO))))
    if len(batch)==32:flush()
   if batch:flush()
  results.append(dict(BlockIndex=bi,Part=number,Entries=entries,VariableRecords=records,ExactVariables=info(variables),
   Points={p:dict(ExactConstant=info(path)) for p,path in constantpaths.items()},OriginalA=part['A'],OriginalB=part['B']))
  entry_count+=entries;coefficient_count+=records
 assert set(diagonals)==set(range(n));rowpowers=[-((dyadic_upper_power(diagonals[i],F)+1)//2) for i in range(n)]
 root2={}
 @lru_cache(maxsize=16384)
 def decimal(q):
  old=ctx.prec
  try:
   while True:
    root2.setdefault(ctx.prec,arb(2).sqrt());v=arb(q[0])+root2[ctx.prec]*arb(q[1]);text=v.str(260,radius=False)
    if not v.contains(0) and (v-arb(text)).abs_upper()<v.abs_lower()*arb('1e-250'):return text
    ctx.prec*=2;assert ctx.prec<=32768,'Coefficient rounding not certified'
  finally:ctx.prec=old
 for result in results:
  part=result['Part'];native=folder/('part-%d.variables.scaled.dat-s.gz'%part);count=0
  with gzip.open(result['ExactVariables']['Path'],'rt') as original,gzip.open(native,'wt',compresslevel=1) as stream:
   for line in original:
    i,j,row=json.loads(line);factor=F(2)**(rowpowers[i]+rowpowers[j])
    for k,raw in row:
     q=Q.parse(raw);transformed=scale(q,factor);assert scale(transformed,1/factor)==q
     stream.write('%d %d %d %d %s\n'%(k,block['NativeBlock'],i+1,j+1,decimal(transformed)));count+=1
  assert count==result['VariableRecords'];result['SharedVariables']=info(native,NativeRecords=count)
  for point,record in result['Points'].items():
   native=folder/('part-%d.'%part+point.replace('.','p')+'.constants.scaled.dat-s.gz');count=0
   with gzip.open(record['ExactConstant']['Path'],'rt') as original,gzip.open(native,'wt',compresslevel=1) as stream:
    for line in original:
     i,j,raw=json.loads(line);q=Q.parse(raw)
     if not any(q):continue
     factor=F(2)**(rowpowers[i]+rowpowers[j]);transformed=scale(q,-factor);assert scale(transformed,-1/factor)==q
     stream.write('0 %d %d %d %s\n'%(block['NativeBlock'],i+1,j+1,decimal(transformed)));count+=1
   record['NativeConstant']=info(native,NativeRecords=count)
 result=dict(Passed=True,BlockIndex=bi,NativeBlock=block['NativeBlock'],Order=n,Rows=rowpowers,Files=results,
  Entries=entry_count,TransformedVariableRecords=coefficient_count,ExactFullDerivativeInverseReplayed=True,AllConstantShiftsExact=True,
  CommonVariableCoefficientsBothRadiiChecked=True,OriginalAllConesPreserved=True,CoordinateChartSHA256=CFG['CoordinateChartSHA256'],
  NativeRelativeCoefficientRoundingBound='1e-250',SolverPrecisionBits=512,OriginalScientificJobsUnchanged=True)
 receipt.write_text(json.dumps(result,separators=(',',':')));return result

def main():
 global CFG,S,CHART,ANCHOR,POWERS
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 CFG=json.loads(Path(os.environ['WARD_RECHART_TASK']).read_text());S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(mode=0o700,exist_ok=True)
 assert S.parent==Path('/tmp') and S.name.startswith('su3-high-Ward-project-radius-');FETCH.S=S
 assert sha(CFG['CoordinateChart'])==CFG['CoordinateChartSHA256']
 memory={k:int(v.split()[0])*1024 for k,v in (line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())}
 assert memory['MemAvailable']>=48*1024**3 and shutil.disk_usage(S).free>=16*1024**3
 with gzip.open(CFG['CoordinateChart'],'rt') as stream:chart=json.load(stream)
 assert chart['Variables']==488 and chart['PhysicalConesPreserved']==348 and chart['NoConstraintsDeleted']
 CHART=dict(RationalMatrix=M([[F(v) for v in row] for row in chart['RationalMatrix']]),RationalInverse=M([[F(v) for v in row] for row in chart['RationalInverse']]),
  RowRadicalPowers=chart['RowRadicalPowers'],ColumnRadicalPowers=chart['ColumnRadicalPowers'])
 ANCHOR=[Q.parse(v) for v in chart['AnchorOriginalQ']];POWERS=chart['EntryPowersTwo'];ctx.threads=1;done=[]
 workers=min(len(CFG['BlockSpecs']),int(os.environ.get('SLURM_CPUS_PER_TASK','1')))
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for block in pool.imap_unordered(convert,CFG['BlockSpecs']):
   done.append(block);(S/'progress.json').write_text(json.dumps(dict(Stage='exact-full-cone-coordinate-transform',CompletedBlocks=[b['BlockIndex'] for b in done],ExpectedBlocks=CFG['Blocks'])))
 return dict(Passed=True,Label=CFG['Label'],Blocks=sorted(b['BlockIndex'] for b in done),BlockResults=done,Files=[f for b in done for f in b['Files']],
  CoordinateChartSHA256=CFG['CoordinateChartSHA256'],NoEquationsRegenerated=True,AllDerivativeInverseIdentitiesChecked=True,Node=os.uname().nodename,OutputRoot=str(S),
  Variables=488,PrecisionBits=512,NativeSolversUnchanged=True,PhysicalBoundCertified=False)
if __name__=='__main__':
 try:result=main()
 except BaseException:result=dict(Passed=False,Error=traceback.format_exc(),NativeSolversUnchanged=True)
 print(json.dumps(result,separators=(',',':')),flush=True)
 if not result['Passed']:sys.exit(1)
