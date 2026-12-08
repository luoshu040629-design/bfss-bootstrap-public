"""Follow the parent fingerprint actually saved by every projected child."""
import hashlib,json,os,time
from pathlib import Path
from build_radial_sdp import read
from fermionic_kinematics import HERE

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def resolve_cascade(outer):
 original=read(outer/'cascade.json');final=HERE/original[-1]['model'];index={}
 for path in HERE.glob('**/reduced/manifest.json'):
  index.setdefault(sha(path),[]).append(path.parent.parent)
 preferred={str(HERE/r['model']):r for r in original};back=[];cursor=final;seen=set()
 while True:
  assert cursor not in seen,'Cycle in saved projection-parent fingerprints';seen.add(cursor)
  model=read(cursor/'model.json');manifest=read(cursor/'reduced/manifest.json')
  assert manifest['source_model_sha256']==sha(cursor/'model.json'),'Reduced matrices have stale source metadata: '+str(cursor)
  record=dict(preferred.get(str(cursor),{}));record.update(model=str(cursor.relative_to(HERE)),variables=manifest['variables'],cones=len(manifest['cones']),
     total_cone_orders=sum(b['order'] for b in manifest['cones']),reduced_manifest_sha256=sha(cursor/'reduced/manifest.json'),source_model_sha256=sha(cursor/'model.json'))
  back.append(record)
  if not model.get('dual_face_projected_exactly'):break
  wanted=model['source_model_sha256'];choices=index.get(wanted,[]);assert choices,'Historical parent manifest is missing: '+wanted
  if outer in choices:parent=outer
  elif cursor.parent in choices:parent=cursor.parent
  else:parent=sorted(choices,key=lambda p:('/native-exact-cache/' not in str(p),str(p)))[0]
  assert sha(parent/'reduced/manifest.json')==wanted
  cursor=parent
 assert cursor==outer,'Historical chain does not reach the original immutable outer model'
 chain=list(reversed(back));report=dict(actual_source_parent_fingerprints_followed=True,solver_input_unchanged=True,
   descriptive_old_cascade=original,actual_cascade=chain,changed_descriptive_ancestors=[r['model'] for r in chain if r['model'] not in {x['model'] for x in original}])
 path=outer/'actual-source-cascade-audit.json';temp=path.with_name(path.name+'.'+str(os.getpid())+'.'+str(time.time_ns())+'.tmp');temp.write_text(json.dumps(report,indent=2));temp.replace(path)
 return chain
