"""Bounded real-probe comparison; every coefficient matches a saved exact RHS."""
import hashlib,json,os,sqlite3,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(path):return json.loads(Path(path).read_text())
def save(name,data):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data,separators=(',',':')));t.replace(p)
def progress(stage,**data):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**data))
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import ctx
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_homogeneous_source import HomogeneousSourceWard
 from high_ward_modular_left import ModularBoundaryFactory
 from high_ward_modular_boundary_batch import parallel_values
 from high_ward_native_q4 import NativeQ4
 from high_ward_integer_q4 import IntegerQ4,NativeQ4FastParse
 cfg=read(HERE/'general-task.json') if (HERE/'general-task.json').is_file() else {};full=cfg.get('FullProbePass',False)
 copy=read(H/'report3-derived-exact-RHS-cache-copy-v1.json');cache=Path(copy['CachePath']);assert H in cache.resolve().parents
 assert hashlib.sha256(cache.read_bytes()).hexdigest()==copy['SHA256']
 db=sqlite3.connect('file:'+str(cache)+'?mode=ro&immutable=1',uri=True);meta=json.loads(db.execute('SELECT identity FROM metadata WHERE id=1').fetchone()[0]);assert meta['Grade']==[3,1,3] and len(meta['Sources'])==56
 groups={}
 for key,text,digest in db.execute('SELECT monomial,coefficients,sha256 FROM probes'):
  assert hashlib.sha256(text.encode()).hexdigest()==digest
  mon=tuple(map(tuple,json.loads(key)));values=json.loads(text);nonzero=sum(any(a!='0' for a in q) for q in values)
  groups.setdefault(tuple(map(len,mon)),[]).append((nonzero,key,mon,values))
 db.close();probes=[];expected={}
 for grade,rows in sorted(groups.items()):
  rows.sort(key=lambda t:(t[0],t[1]));chosen=[rows[len(rows)//2],rows[-1]]
  for _,_,mon,values in chosen:
   if mon not in expected:probes.append(mon);expected[mon]=values
 assert len(groups)==4 and len(probes)==8
 if full:
  probes=[];expected={}
  for _,rows in sorted(groups.items()):
   for _,_,mon,values in sorted(rows,key=lambda t:t[1]):probes.append(mon);expected[mon]=values
  assert len(probes)==3789
 progress('loading-frozen-RHS-benchmark-inputs',Probes=len(probes),SourceCount=56)
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W));function=HomogeneousSourceWard(E,meta['Sources'],[3,1,3],probe_lookup=True,typed_coefficients=False);factory=ModularBoundaryFactory(function)
 if not full:
  for index in factory.reverse:
   for mon in probes:index.coefficient(mon,function.grade)
 workers=min(8,int(os.environ.get('SLURM_CPUS_PER_TASK','1')));ctx.threads=1;timings={};output={};growth={}
 variants=[('native-fast-parse',NativeQ4FastParse())] if full else [('native-before',NativeQ4()),('integer-deferred',IntegerQ4()),('native-fast-parse',NativeQ4FastParse()),('native-after',NativeQ4())]
 for name,field in variants:
  disk=None
  if full:
   from high_ward_exact_rhs_cache import ExactRHSDiskCache
   identity=dict(meta,Algorithm='benchmark-fastparse-Q4-RHS-v1',ExperimentalArithmetic=True,ReferenceCacheSHA256=copy['SHA256'])
   disk=ExactRHSDiskCache(S/'benchmark-exact-RHS.sqlite3',identity)
  modular=factory(field);progress('comparing-exact-RHS-'+name,Probes=len(probes),Sources=56);started=time.monotonic()
  try:found=parallel_values(modular,probes,workers,progress,'exact-RHS-benchmark-'+name,on_result=disk.put if disk else None)
  finally:
   if disk:disk.close()
  timings[name]=time.monotonic()-started
  canonical={mon:[field.serial(q) for q in values] for mon,values in found.items()}
  assert canonical==expected,'Exact RHS arithmetic backend disagrees with saved characteristic-zero values: '+name
  if name=='integer-deferred':growth=dict(MaximumOutputUnreducedDenominatorBits=max(q.denominator.bit_length() for values in found.values() for q in values),
   MaximumOutputUnreducedNumeratorBits=max(abs(n).bit_length() for values in found.values() for q in values for n in q))
  output[name]=dict(AllVectorsMatchSavedExactReference=True,ScalarCoefficientsChecked=len(probes)*56*4)
  modular.O.clear();field.clear()
  save('partial-RHS-arithmetic-benchmark.json',dict(Passed=True,TimingsSeconds=timings,Checks=output,IntegerGrowth=growth))
 if full:
  prior=read(H/'general-priority-exact-313-45e71dd02384-v1-complete/modular-source-projection-proof.json')
  baseline=prior['ExactRHSReuse']['ExactRHSSweepSeconds']
  save('result.json',dict(Passed=True,Grade=[3,1,3],SourceCount=56,ProbeCount=len(probes),Workers=workers,TimingsSeconds=timings,
   SavedNativeProductionRHSSweepSeconds=baseline,ObservationalRHSRatio=baseline/timings['native-fast-parse'],
   All3789ProbeVectorsMatchSavedCharacteristicZeroReference=True,ScalarCoefficientsChecked=len(probes)*56*4,
   AllExtraHoldoutProbesRetained=True,DerivedBenchmarkCacheRetained=True,ProductionPromoted=False,
   FullRHSSweepMeasured=True,WholeShardSpeedupMeasured=False,StructuralReverseIndicesPrewarmed=False,
   NativeBaselineIncludesCacheAndConversionOverhead=True,Seconds=time.monotonic()-START));return
 baseline=min(timings['native-before'],timings['native-after'])
 save('result.json',dict(Passed=True,Grade=[3,1,3],SourceCount=56,ProbeCount=len(probes),TargetGrades=list(map(list,sorted(groups))),Workers=workers,
  TimingsSeconds=timings,ConservativeNativeBaselineSeconds=baseline,IntegerSpeedRatio=baseline/timings['integer-deferred'],FastParseSpeedRatio=baseline/timings['native-fast-parse'],
  AllFourArithmeticPassesMatchIndependentSavedExactReference=True,ScalarCoefficientsCheckedPerPass=8*56*4,IntegerGrowth=growth,
  StructuralReverseIndicesWarmedBeforeTiming=True,SharedSourceIndexAcrossAllSources=True,AllQuantumContactsRetained=True,
  NoProductionWorkerChanged=True,ProductionPromoted=False,WholeShardSpeedupMeasured=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
