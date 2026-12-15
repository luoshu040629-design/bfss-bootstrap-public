"""Release x2 as variable489 by exact affine reuse of both anchor constants."""
import gzip,json,multiprocessing,os,shutil,sys,traceback
from functools import lru_cache
from itertools import zip_longest
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
import full_raw_radius_family_worker_v1 as FETCH
from flint import fmpq as F,arb,ctx
CFG=None;S=None
def radius_derivative(a,b):
 q=tuple((y-x)*F(8,9) for x,y in zip(a,b));assert tuple(x+v*F(9,8) for x,v in zip(a,q))==b
 return q
def convert(item):
 ctx.prec=1536;ctx.threads=1;bi=item['BlockIndex'];part=item['Part'];folder=S/('block-%03d'%bi);folder.mkdir(exist_ok=True)
 a=FETCH.get(item['A'],'source-%d-%d-A.gz'%(bi,part));b=FETCH.get(item['B'],'source-%d-%d-B.gz'%(bi,part));ep=folder/('radius-%d.exact.jsonl.gz'%part);np=folder/('radius-%d.native.dat-s.gz'%part);root2={};count=0;entries=0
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
   ca=tuple(F(v) for v in ra);cb=tuple(F(v) for v in rb);q=radius_derivative(ca,cb);exact.write(json.dumps([ia,ja,[str(v) for v in q]],separators=(',',':'))+'\n');entries+=1
   if any(q):
    exponent=item['RowPowersTwo'][ia]+item['RowPowersTwo'][ja];factor=F(2)**exponent;scaled=tuple(v*factor for v in q);assert tuple(v/factor for v in scaled)==q
    native.write('489 %d %d %d %s\n'%(item['NativeBlock'],ia+1,ja+1,decimal(scaled)));count+=1
 return dict(BlockIndex=bi,Part=part,Entries=entries,Points={},SharedVariables=FETCH.info(np,NativeRecords=count),ExactVariables=FETCH.info(ep),
  ExactAffineDifferenceInverseChecked=True,OriginalA=item['A'],OriginalB=item['B'])
def main():
 global CFG,S
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 CFG=json.loads(Path(os.environ['WARD_GLOBAL_X2_TASK']).read_text());S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(mode=0o700,exist_ok=True);FETCH.S=S
 assert S.parent==Path('/tmp') and S.name.startswith('su3-high-Ward-project-radius-')
 assert shutil.disk_usage(S).free>16*1024**3;ctx.threads=1;results=[];workers=min(len(CFG['Parts']),int(os.environ.get('SLURM_CPUS_PER_TASK','1')))
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for result in pool.imap_unordered(convert,CFG['Parts']):results.append(result)
 return dict(Passed=True,Label=CFG['Label'],Blocks=CFG['Blocks'],Files=results,Variables=489,PhysicalCones=348,PrecisionBits=512,OutputRoot=str(S),
  CoordinateChartSHA256=CFG['CoordinateChartSHA256'],NoEquationsRegenerated=True,AllRadiusCoefficientInverseMapsChecked=True,NativeSolversUnchanged=True)
if __name__=='__main__':
 try:result=main()
 except BaseException:result=dict(Passed=False,Error=traceback.format_exc(),NativeSolversUnchanged=True)
 print(json.dumps(result,separators=(',',':')),flush=True)
 if not result['Passed']:sys.exit(1)
