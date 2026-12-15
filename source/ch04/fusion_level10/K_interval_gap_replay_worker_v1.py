"""Recompute the gap of one fully captured generation, without residual gates."""
import gzip,json,os,sys,traceback
from fractions import Fraction
from pathlib import Path
from flint import fmpq as F,arb,ctx
from K_interval_runtime_v1 import read,sha
from full_raw_live_checkpoint_decode_v1 import decode_group

def q(text):return F(str(Fraction(text)))
def gap_guard(primal,dual,primal_abs,dual_abs,asymmetry,F):
 # More than 2^32 operations at 512 bits still fit well inside this envelope.
 err=F(2)**-450*(1+primal_abs+dual_abs)+asymmetry
 denominator=max(F(1),abs(primal+dual)-2*err)
 return (abs(primal-dual)+2*err)/denominator,err
def show(value):return arb(value).str(70,radius=False)

def main():
 ctx.prec=1536;ctx.threads=1;cfg=read(sys.argv[1]);manifest=Path(cfg['NativeManifest']);assert sha(manifest)==cfg['NativeManifestSHA256'];m=read(manifest)['Points'][cfg['Point']];assert m['Variables']==488 and m['Blocks']==348 and m['PrecisionBits']==512
 mem=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))*1024;assert mem>=64*1024**3
 header=m['Headers'][cfg['Point']].splitlines();assert header[0].startswith('* sdpb.objectiveConst ');offset=q(header[0].split()[-1]);coefficients=[q(v) for v in header[4].split()];assert len(coefficients)==488
 x=None;dual=offset;dual_abs=abs(offset);asym=F(0);covered=set();constant_records=0;fragments=0
 allowed=Path('/tmp/su3-K-interval-constants-v1').resolve()
 for group,source in sorted(cfg['Sources'].items(),key=lambda item:int(item[0])):
  vector,arrays,corrections,proof=decode_group(source['Directory'],cfg['Point'],int(group),cfg['Generation'],m['Orders'],488,cfg['Grid'],F)
  if x is None:x=vector
  assert vector==x and proof['InputManifestSHA256']==cfg['NativeManifestSHA256']
  for bi in proof['Blocks']:
   assert bi not in covered;covered.add(bi);y=arrays['Y',bi];skew=corrections['Y',bi]
   for fragment in m['Cones'][str(bi)]['Points'][cfg['Point']]:
    path=Path(fragment['Path'])
    if allowed not in path.resolve().parents:continue
    assert sha(path)==fragment['SHA256'];fragments+=1
    with gzip.open(path,'rt') as stream:
     count=0
     for line in stream:
      k,b,i,j,value=line.split();assert int(k)==0 and int(b)==bi+1;i=int(i)-1;j=int(j)-1;assert 0<=i<=j<len(y);a=q(value);weight=1 if i==j else 2;term=a*y[i][j]*weight;dual+=term;dual_abs+=abs(term);asym+=abs(a)*weight*skew;count+=1
    assert count==fragment['NativeRecords'];constant_records+=count
  del arrays
 assert covered==set(range(348)) and fragments>0 and constant_records<2**32
 primal=offset+sum((c*v for c,v in zip(coefficients,x)),F(0));primal_abs=abs(offset)+sum((abs(c*v) for c,v in zip(coefficients,x)),F(0));upper,error=gap_guard(primal,dual,primal_abs,dual_abs,asym,F)
 result=dict(Passed=True,Point=cfg['Point'],Sense=cfg['Sense'],JobID=cfg['JobID'],Generation=cfg['Generation'],NativeManifestSHA256=cfg['NativeManifestSHA256'],CaptureManifestSHA256=sha(sys.argv[1]),All348XYBlocksDecoded=True,GlobalXExactlyIdenticalAcrossAllRanks=True,ConstantRecordsReplayed=constant_records,ConstantFragmentsSHA256Verified=fragments,PrimalObjective=show(primal),DualObjective=show(dual),CapturedGapUpperBound=show(upper),CapturedGapUpperExact=str(upper),ObjectiveRoundoffAndSymmetryEnvelope=show(error),GapQualified=upper<=F(1,10**7),NoPrimalOrDualResidualGate=True,GapComputedFromThisCapturedGeneration=True,LiveCheckpointNotNativeOptimal=True,PhysicalBoundCertified=False)
 print(json.dumps(dict(Type='K-live-gap-replay-complete',Result=result),separators=(',',':')),flush=True)

if __name__=='__main__':
 try:main()
 except Exception:print(json.dumps(dict(Type='K-live-gap-replay-error',Error=traceback.format_exc())),flush=True);raise
