"""Use one immutable tested exporter with a separate node-local shard task."""
import hashlib,json,os,shutil,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
def main():
 root=Path(os.environ['WARD_OUTPUT_ROOT']);assert root.parent==Path('/tmp') and root.name.startswith('su3-high-Ward-project-')
 task=json.loads(os.environ['WARD_FULL_EXPORT_TASK']);assert set(task)=={'Shard','Blocks'}
 assert isinstance(task['Shard'],int) and 0<=task['Shard']<1000
 assert task['Blocks'] and len(set(task['Blocks']))==len(task['Blocks']) and all(isinstance(i,int) and 0<=i<348 for i in task['Blocks'])
 root.mkdir(exist_ok=True);runtime=root/'runtime-source';runtime.mkdir(exist_ok=True)
 hashes={}
 for name in ['high_ward_partial_full_export.py','high_ward_partial_full_export_relay.py','high_ward_project_relay.py']:
  raw=(HERE/name).read_bytes();p=runtime/name
  if p.is_file():assert p.read_bytes()==raw
  else:p.write_bytes(raw)
  hashes[name]=hashlib.sha256(raw).hexdigest()
 (runtime/'general-task.json').write_text(json.dumps(task,separators=(',',':')))
 (root/'bootstrap-proof.json').write_text(json.dumps(dict(Passed=True,Task=task,ScientificSourceSHA256=hashes,ImmutableSource=str(HERE))))
 env=dict(os.environ);env['PYTHONPATH']=str(HERE)+os.pathsep+env.get('PYTHONPATH','')
 os.execve(sys.executable,[sys.executable,'-u',str(runtime/'high_ward_partial_full_export_relay.py')],env)
if __name__=='__main__':main()
