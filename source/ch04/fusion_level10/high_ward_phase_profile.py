"""Bounded real 503-shard coefficient profiling without restarting a worker."""
import cProfile,json,os,pstats,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_timing_ledger import TimingLedger
 timer=TimingLedger();start=time.monotonic()
 with timer.scope('T1_load_init'):
  from high_ward_frozen_sources import load_frozen_q_sources
  from high_ward_coefficient_oracle import CoefficientOracle
  from high_ward_general_gram import GramTransport
  from high_ward_homogeneous_source import HomogeneousSourceWard
  from high_ward_modular_left import ModularBoundaryFactory,FourSplitField
  from high_ward_crt_projection import split_primes
  from high_ward_native_q4 import regression
  from finite_field import sqrt_mod
  k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
  from source.ch04.full_color_rotation import ward as W
  E=GramTransport(k,W,CoefficientOracle(k,W));basis=read(H/'general-source-503-plan-v1-complete/selected-source-basis.json');selected=[r for i,r in enumerate(basis['SelectedSources']) if i%41==0]
  function=HomogeneousSourceWard(E,selected,[5,0,3],probe_lookup=True);factory=ModularBoundaryFactory(function)
  probes=[]
  for tag in ['4-0-4','7-0-2']:
   raw=read(H/('general-fast-minor-'+tag+'-join-v1-complete/minor.json'));probes.append(tuple(map(tuple,raw['CoefficientRows'][0]['Monomial'])))
  prime=next(split_primes());modular=FourSplitField(prime,sqrt_mod(2,prime),sqrt_mod(-1,prime));native,native_proof=regression(E.Q)
 profiles={};values={}
 for name,field in [('modular',modular),('exact-native',native)]:
  with timer.scope('T1_load_init'):
   current=factory(field);current.coefficient(((),(),()))
   selected_oracle=current.row_oracle_cache[current.O];original=selected_oracle.component_rows
   def component(*args,_function=original,**kwargs):
    with timer.scope('T2_lowering_cg'):return _function(*args,**kwargs)
   selected_oracle.component_rows=component
   for source in current.source_cache[current.O]:
    coupling=source.coupling
    def wrapped(*args,_function=coupling,**kwargs):
     with timer.scope('T2_lowering_cg'):return _function(*args,**kwargs)
    source.coupling=wrapped
  profiler=cProfile.Profile();before=timer.snapshot();vectors=[];profiler.enable()
  for i,mon in enumerate(probes):
   save('progress.json',dict(Stage='profile-'+name,Completed=i,Total=len(probes),Seconds=time.monotonic()-start))
   with timer.scope('T3_eval_vi'):vectors.append(current.coefficient(mon))
  profiler.disable();stats=pstats.Stats(profiler);top=[]
  for key,item in sorted(stats.stats.items(),key=lambda x:x[1][2],reverse=True)[:30]:
   cc,nc,tt,ct,callers=item;top.append(dict(Function=key[2],File=Path(key[0]).name,Line=key[1],Calls=nc,PrimitiveCalls=cc,InternalSeconds=tt,CumulativeSeconds=ct))
  after=timer.snapshot();profiles[name]=dict(ExclusiveSeconds={bucket:after['Seconds'].get(bucket,0)-before['Seconds'].get(bucket,0) for bucket in ['T2_lowering_cg','T3_eval_vi']},TopFunctions=top,Sources=len(selected),Probes=len(probes),NativeField=(name=='exact-native'))
  values[name]=vectors;save('phase-profile-progress.json',dict(Profiles=profiles,Ledger=timer.snapshot()))
 with timer.scope('T5_verify_audit'):
  assert [[modular.parse(q) for q in row] for row in values['exact-native']]==values['modular']
 result=dict(Passed=True,Grade=[5,0,3],SelectedSources=len(selected),ProbesPerArithmetic=len(probes),Profiles=profiles,Ledger=timer.snapshot(),NativeArithmeticProof=native_proof,
  ExactVectorsReduceToAllFourModularEmbeddings=True,Scope='bounded two-probe real-503 coefficient profile',FullShardWallTimeProfile=False,
  T4_solve_Mc='not measured in this bounded coefficient profile; production uses native modular matrix solves',T6_elim_flint='separate external jobs; not part of this wall-time denominator',
  ExistingScientificWorkersUnchanged=True,NoAuditDisabled=True,Seconds=time.monotonic()-start)
 save('result.json',result)
if __name__=='__main__':main()
