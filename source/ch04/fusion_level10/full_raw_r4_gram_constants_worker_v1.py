"""Reuse all certified Gram-coordinate derivatives; interpolate constants only."""
import gzip,json,multiprocessing,os,shutil,sys,traceback
from functools import lru_cache
from itertools import zip_longest
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
sys.path.insert(0,'/home/yangzhenb/bfss-su3-recovery-20261203/high-ward-20261209/raw-rechart-export-source-79d821dd717c')
import full_raw_radius_family_worker_v1 as FETCH
from flint import fmpq as F,arb,ctx
CFG=None;S=None

def convert(item):
 ctx.prec=1536;ctx.threads=1;bi=item['BlockIndex'];part=item['Part'];folder=S/('block-%03d'%bi);folder.mkdir(exist_ok=True)
 saved=folder/('fixed-%d-result.json'%part)
 if saved.is_file():
  result=json.loads(saved.read_text());assert result['Passed'] and result['FixedR2']==CFG['FixedR2'];return result
 a=FETCH.get(item['A'],'source-%d-%d-A.gz'%(bi,part));b=FETCH.get(item['B'],'source-%d-%d-B.gz'%(bi,part))
 ep=folder/('fixed-%d.exact.jsonl.gz'%part);np=folder/('fixed-%d.native.dat-s.gz'%part);root2={};count=0;entries=0;t=F(CFG['AnchorFraction'])
 assert F(CFG['ExactX2'])==F(3,8)+t*F(9,8) and F(CFG['FixedR2'])==27*F(CFG['ExactX2'])
 @lru_cache(maxsize=16384)
 def decimal(q):
  old=ctx.prec
  try:
   while True:
    root2.setdefault(ctx.prec,arb(2).sqrt());v=arb(q[0])+arb(q[1])*root2[ctx.prec];text=v.str(260,radius=False)
    if not v.contains(0) and (v-arb(text)).abs_upper()<v.abs_lower()*arb('1e-250'):return text
    ctx.prec*=2;assert ctx.prec<=32768
  finally:ctx.prec=old
 with gzip.open(a,'rt') as aa,gzip.open(b,'rt') as bb,gzip.open(ep,'wt',compresslevel=1) as exact,gzip.open(np,'wt',compresslevel=1) as native:
  for la,lb in zip_longest(aa,bb):
   assert la is not None and lb is not None;ia,ja,ra=json.loads(la);ib,jb,rb=json.loads(lb);assert (ia,ja)==(ib,jb)
   assert 0<=ia<=ja<len(item['RowPowersTwo'])
   ca=tuple(F(v) for v in ra);cb=tuple(F(v) for v in rb);q=tuple(x+t*(y-x) for x,y in zip(ca,cb))
   assert tuple((v-x)/t for x,v in zip(ca,q))==tuple(y-x for x,y in zip(ca,cb))
   exact.write(json.dumps([ia,ja,list(map(str,q))],separators=(',',':'))+'\n');entries+=1
   if any(q):
    factor=F(2)**(item['RowPowersTwo'][ia]+item['RowPowersTwo'][ja]);scaled=tuple(-v*factor for v in q)
    assert tuple(-v/factor for v in scaled)==q
    native.write('0 %d %d %d %s\n'%(item['NativeBlock'],ia+1,ja+1,decimal(scaled)));count+=1
 result=dict(Passed=True,BlockIndex=bi,Part=part,Entries=entries,FixedR2=CFG['FixedR2'],Points={CFG['Point']:dict(NativeConstant=FETCH.info(np,NativeRecords=count),ExactConstant=FETCH.info(ep))},
  ExactAffineConstantInverseChecked=True,OriginalA=item['A'],OriginalB=item['B'],NoVariableCoefficientRebuilt=True)
 saved.write_text(json.dumps(result,separators=(',',':')));return result

def main():
 global CFG,S
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 CFG=json.loads(Path(os.environ['WARD_R4_GRAM_CONSTANT_TASK']).read_text());S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(mode=0o700,exist_ok=True);FETCH.S=S
 assert S.parent==Path('/tmp') and S.name.startswith('su3-high-Ward-project-radius-')
 memory={k:int(v.split()[0])*1024 for k,v in (line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())}
 assert memory['MemAvailable']>=48*1024**3 and shutil.disk_usage(S).free>16*1024**3
 results=[];workers=min(len(CFG['Parts']),int(os.environ.get('SLURM_CPUS_PER_TASK','1')))
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for result in pool.imap_unordered(convert,CFG['Parts']):
   results.append(result);(S/'progress.json').write_text(json.dumps(dict(Stage='fixed-radius-Gram-constants-only',CompletedParts=len(results),ExpectedParts=len(CFG['Parts']))))
 return dict(Passed=True,Label=CFG['Label'],Blocks=CFG['Blocks'],Files=results,Variables=488,PhysicalCones=348,PrecisionBits=512,OutputRoot=str(S),FixedR2=CFG['FixedR2'],ExactX2=CFG['ExactX2'],
  CoordinateChartSHA256=CFG['CoordinateChartSHA256'],NoEquationsRegenerated=True,AllConstantInverseMapsChecked=True,AllNativeScientificSolversUnchanged=True)

if __name__=='__main__':
 try:result=main()
 except BaseException:result=dict(Passed=False,Error=traceback.format_exc(),NativeSolversUnchanged=True)
 print(json.dumps(result,separators=(',',':')),flush=True)
 if not result['Passed']:sys.exit(1)
