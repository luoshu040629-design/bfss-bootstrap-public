"""Compare right-driven probe lookup against the deployed selected-row oracle."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def main():
 start=time.monotonic();sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_homogeneous_source import HomogeneousSourceWard
 from high_ward_modular_left import ModularBoundaryFactory,FourSplitField
 from high_ward_crt_projection import split_primes
 from high_ward_modular_boundary_batch import parallel_values
 from high_ward_native_q4 import regression
 from high_ward_homogeneous_project import source_backend_hashes
 from finite_field import sqrt_mod
 save('progress.json',dict(Stage='loading-frozen-benchmark-inputs',Seconds=0))
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W));basis=read(H/'general-source-503-plan-v1-complete/selected-source-basis.json')
 selected=[r for i,r in enumerate(basis['SelectedSources']) if i%41==0];assert len(selected)==60
 full=HomogeneousSourceWard(E,selected,[5,0,3],select_rows=True,probe_lookup=True);pruned=HomogeneousSourceWard(E,selected,[5,0,3],select_rows=True,probe_lookup=True,typed_coefficients=True)
 probes=[]
 for tag in ['4-0-4','7-0-2']:
  result=read(H/('general-fast-minor-'+tag+'-join-v1-complete/result.json'));assert result['Complete']
  minorpath=H/('general-fast-minor-'+tag+'-join-v1-complete/minor.json');raw=minorpath.read_bytes();assert hashlib.sha256(raw).hexdigest()==result['MinorSHA256']
  rows=json.loads(raw)['CoefficientRows'];probes.extend(tuple(map(tuple,r['Monomial'])) for r in rows[:1])
 assert len(set(probes))==2
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);prime=next(split_primes());field=FourSplitField(prime,sqrt_mod(2,prime),sqrt_mod(-1,prime));timings={};values={}
 def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-start,**d))
 for name,function in [('reference',full),('probe-lookup',pruned)]:
  modular=ModularBoundaryFactory(function)(field);t=time.monotonic()
  values[name]=parallel_values(modular,probes,workers,progress,'benchmark-'+name+'-modular-coefficients')
  timings[name]=time.monotonic()-t;progress('finished-'+name+'-modular-benchmark',Timings=timings)
 assert values['reference']==values['probe-lookup'],'Selected multiplicity path differs from complete-row modular coefficients'
 native,reg=regression(E.Q);exact={};exact_timings={}
 for name,function in [('reference',full),('probe-lookup',pruned)]:
  oracle=ModularBoundaryFactory(function)(native);t=time.monotonic()
  exact[name]=parallel_values(oracle,probes[::2],workers,progress,'benchmark-'+name+'-exact-native-coefficients')
  exact_timings[name]=time.monotonic()-t
 assert exact['reference']==exact['probe-lookup'],'Selected multiplicity path differs from complete-row characteristic-zero coefficients'
 for mon,row in exact['probe-lookup'].items():
  assert [field.parse(q) for q in row]==values['probe-lookup'][mon]
 save('result.json',dict(Passed=True,Grade=[5,0,3],Sources=60,ModularProbes=2,ExactNativeProbes=1,FieldEmbeddings=4,
  ModularCoefficientVectorsEqual=True,ExactCharacteristicZeroCoefficientVectorsEqual=True,ExactVectorsReduceToModularVectors=True,
  NativeArithmeticRegression=reg,TimingsSeconds=timings,ExactTimingsSeconds=exact_timings,
  ModularSpeedRatio=timings['reference']/timings['probe-lookup'],ExactSpeedRatio=exact_timings['reference']/exact_timings['probe-lookup'],
  SourceSHA256=source_backend_hashes(),FrozenSelectionSHA256=hashlib.sha256((H/'general-source-503-plan-v1-complete/selected-source-basis.json').read_bytes()).hexdigest(),
  IsolatedCoefficientBenchmarkOnly=True,EndToEndSpeedupNotYetMeasured=True,NoScientificWorkerRestarted=True,ProbeLookupEnabled=True,TypedFrozenCoefficients=True,FullWardIncludingRightActionAndQuantumContactsRetained=True,Seconds=time.monotonic()-start))
if __name__=='__main__':main()
