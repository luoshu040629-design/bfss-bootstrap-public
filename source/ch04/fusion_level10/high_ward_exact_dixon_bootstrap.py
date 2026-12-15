"""Run selected exact sources only after the full native-Dixon Ward gate."""
import json,os,shutil,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
def main():
 root=Path(os.environ['WARD_OUTPUT_ROOT']);assert root.parent==Path('/tmp') and root.name.startswith('su3-high-Ward-project-')
 task=json.loads(os.environ['WARD_HOMOGENEOUS_TASK'])
 assert task['ProjectionBackend']=='native-exact-dixon' and task['ExactRHSReuse'] and task['ProbeLookupEnabled']
 assert not task.get('TypedFrozenCoefficients') and not task.get('OnePrimeScout')
 assert task['GateRegistry'] in ['native-dixon-source-gate-result-v1.json','optimized-dixon-source-gate-result-v1.json','unrestricted-optimized-dixon-source-gate-result-v1.json']
 runtime=root/'runtime-source';runtime.mkdir(parents=True,exist_ok=True);base=HERE.parent/'source-e7c1604d1d96'
 for folder in [base,HERE]:
  for path in folder.glob('*.py'):shutil.copyfile(path,runtime/path.name)
  if (folder/'frozen-source-hashes.json').exists():shutil.copyfile(folder/'frozen-source-hashes.json',runtime/'frozen-source-hashes.json')
 (runtime/'general-task.json').write_text(json.dumps(task,separators=(',',':')))
 env=dict(os.environ);env['PYTHONPATH']=str(HERE)+os.pathsep+str(base)+os.pathsep+env.get('PYTHONPATH','')
 os.execve(sys.executable,[sys.executable,'-u',str(runtime/'high_ward_homogeneous_project_relay.py')],env)
if __name__=='__main__':main()
