"""Continue an online exact RHS snapshot with more allocated CPUs."""
import hashlib,importlib.util,json,os,shutil,sqlite3,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
R=Path(os.environ['WARD_DATA_ROOT']);FINAL=Path(os.environ['WARD_OUTPUT_ROOT']);START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 task=read(HERE/'warm-task.json');origin=task['Origin'];mid=Path(task['IntermediateRoot']);mid.mkdir(exist_ok=True)
 assert mid.parent==Path('/tmp') and FINAL.parent==Path('/tmp') and mid!=FINAL
 stage=mid/'runtime-source';stage.mkdir(exist_ok=True);base=H/'source-e7c1604d1d96';overlay=Path(origin['Source'])
 for folder in [base,overlay]:
  for path in folder.glob('*.py'):shutil.copyfile(path,stage/path.name)
  p=folder/'frozen-source-hashes.json'
  if p.is_file():shutil.copyfile(p,stage/p.name)
 cfg=origin.get('OriginalTask') or read(Path(origin['OutputRoot'])/'runtime-source/general-task.json');(stage/'general-task.json').write_text(json.dumps(cfg,separators=(',',':')))
 cache=mid/'exact-rhs-cache.sqlite3'
 if task.get('OnlineCheckpointFromOrigin'):
  if not cache.is_file():
   old=sqlite3.connect('file:'+str(Path(origin['OutputRoot'])/'exact-rhs-cache.sqlite3')+'?mode=ro',uri=True,timeout=5);backup=sqlite3.connect(str(cache));old.backup(backup,pages=128,sleep=.01);backup.close();old.close()
  checkpoint_sha=sha(cache)
 else:
  snapshot=Path(task['CheckpointPath']);assert sha(snapshot)==task['CheckpointSHA256']
  if not cache.is_file():shutil.copyfile(snapshot,cache)
  checkpoint_sha=task['CheckpointSHA256']
 os.environ['WARD_OUTPUT_ROOT']=str(mid);sys.path[:0]=[str(stage),str(base),str(R/'science-pydeps/python-flint-0.8.0'),str(R)]
 spec=importlib.util.spec_from_file_location('immutable_rhs_project',stage/'high_ward_homogeneous_project.py');original=importlib.util.module_from_spec(spec);spec.loader.exec_module(original)
 original_hashes=original.source_backend_hashes()
 from high_ward_frozen_sources import load_frozen_q_sources
 k=load_frozen_q_sources(str(R),json.dumps(read(stage/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_homogeneous_source import HomogeneousSourceWard
 from high_ward_cached_projection import prepare_grade
 from high_ward_auxiliary_projection_state import prepare as prepare_aux
 from high_ward_gram_scope import action_grades
 from high_ward_zero_scalar import certified_zero_scalar_grade
 from high_ward_exact_rhs_cache import ExactRHSReuse
 def progress(label,**values):
  p=mid/'progress.json';q=p.with_suffix('.tmp');q.write_text(json.dumps(dict(Stage=label,Seconds=time.monotonic()-START,**values)));q.replace(p)
 basis=read(H/cfg['SelectionPath']);grade=cfg['Grade'];assert basis['Passed'] and basis['Grade']==grade
 selected=[s for i,s in enumerate(basis['SelectedSources']) if i%cfg['Shards']==cfg['Index']]
 E=GramTransport(k,W,CoefficientOracle(k,W),progress,cache_directory=mid/'action-cache')
 function=HomogeneousSourceWard(E,selected,grade,probe_lookup=cfg.get('ProbeLookupEnabled',False),typed_coefficients=cfg.get('TypedFrozenCoefficients',False));states=[]
 for target in sorted(action_grades(grade,third=True)):
  if target[2]==0 and sum(target[:2])%2 and sum(target[:2])<9:continue
  if certified_zero_scalar_grade(E.root,target) is not None:continue
  progress('loading-targets-for-warm-RHS',Grade=list(target));states.append(prepare_aux(E,H) if target==(1,0,6) else prepare_grade(E,target,H))
 function.rhs_cache_source_identity=original_hashes
 workers=max(1,int(os.environ['SLURM_CPUS_PER_TASK']));from flint import ctx
 ctx.threads=1;reuse=ExactRHSReuse(function,states,workers,progress);reuse.ensure()
 proof=dict(**reuse.proof,OriginalGeneratorSourceSHA256=original_hashes,CheckpointSHA256=checkpoint_sha,
  AllocatedCPUs=workers,OriginalCPUs=origin['CPUs'],NoSourceOrProbeOmitted=True)
 FINAL.mkdir(exist_ok=True);(FINAL/'warm-rhs-resume-proof.json').write_text(json.dumps(proof,indent=2))
 os.environ['WARD_OUTPUT_ROOT']=str(FINAL)
 from high_ward_tail_recovery import main as finish
 finish();result=read(FINAL/'result.json');result.update(WarmRHSResume=True,ExactRHSProbesReused=proof['ResumedCoefficientProbes'],
  ExactRHSProbesRecomputed=proof['NewCoefficientProbes'],WarmTotalSeconds=time.monotonic()-START,
  WarmControlProgramSHA256=sha(HERE/'high_ward_rhs_recovery.py'))
 (FINAL/'result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
