"""Validate efficient CG(right x Q -> left) sources and their exact metric."""
import base64,gzip,hashlib,importlib.util,io,json,math,os,shutil,sys,tempfile,time,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(tempfile.mkdtemp(prefix='su3-Ward-generator-input-'))
START=time.monotonic()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,d):(S/name).write_text(json.dumps(d,indent=2))
def emit(**d):print(json.dumps(d,separators=(',',':')),flush=True)
def progress(**d):save('progress.json',dict(PID=os.getpid(),Seconds=time.monotonic()-START,**d))
def module(name,file):
 spec=importlib.util.spec_from_file_location(name,R/file);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def construct():
 assert shutil.disk_usage(S).free>=4*1024**3
 mem=dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())
 assert int(mem['MemAvailable'].split()[0])*1024>=32*1024**3
 from high_ward_frozen_sources import load_frozen_q_sources
 cfg=json.loads((HERE/'generator-input-task.json').read_text())
 kernel=load_frozen_q_sources(str(R),json.dumps(cfg['LegacySourceHashes'],sort_keys=True));K=kernel.legacy;S0=K.S;Q=S0.Q
 from source.ch04.full_color_rotation import ward as W
 sym=kernel.symbols
 for kind in 'xpf':
  assert W.B.action()[kind]['bar']==K.H.B.action()[kind]['bar']
  assert [tuple(c/3 for c in z) for z in W.B.action()[kind]['pair']]==K.H.B.action()[kind]['pair']
 task=cfg['Channel'];row=cfg.get('LeftRow',0)
 left=task['LeftSector'];right=task['RightSector'];lspin=task['LeftSpin'];rspin=task['RightSpin']
 vertices={}
 for name in ['fusion-plan.json','ward-fusion-plan.json','all-derivative-plan.json','full-ward-exception-fusion-plan.json']:
  p=R/name
  if p.is_file():
   for v in json.loads(p.read_text()).get('Vertices',[]):vertices[v['Group'],tuple(v['A']),tuple(v['B']),tuple(v['C'])]=v['ID']
 def coupling(index):
  if rspin==[0,0,0,0]:
   assert lspin==[0,0,0,1];return [(0,index,Q.ONE)]
  key=vertices['spin',tuple(rspin),(0,0,0,1),tuple(lspin)]
  return sym.vertex_component(key,1,index)
 d=sym.sector(left);metric=d['OutputComponentMetricFactors']
 hc,hs=metric['Color'],metric['Spin'];source=[{} for _ in range(16)]
 for li in range(len(hs)):
  for ri,alpha,c in coupling(li):
   for ci in range(len(hc)):
    l=sym.component(left,row,ci,li)
    if task.get('LeftSpeciesRelabel'):
     assert task['LeftSpeciesRelabel']=={'X':'P'}
     l={((),m[0],()):q for m,q in l.items() if not m[1] and not m[2]}
    l=W.dagger(l)
    r={ ((),(),()):Q.ONE } if right=='vacuum' else sym.component(right,cfg.get('RightRow',0),ci,ri)
    factor=Q.scale(c,hc[ci]*hs[li])
    for m,z in l.items():
     for n,q in r.items():
      seq=m[2]+n[2]
      if len(set(seq))!=len(seq):continue
      sign=W.B.perm_sign(seq)
      mon=(tuple(sorted(m[0]+n[0])),tuple(sorted(m[1]+n[1])),tuple(sorted(seq)))
      S0.addto(source[alpha],mon,Q.scale(Q.mul(factor,Q.mul(z,q)),sign))
  progress(Stage='generator-input-source',LeftComponents=li+1,TotalLeftComponents=len(hs),Terms=sum(map(len,source)))
 progress(Stage='exact-Q-bracket',Terms=sum(map(len,source)))
 components=[(Q.ONE,kernel.generator('Q',0,i),source[i]) for i in range(16)]
 poly=W.contracted_ward(components,operation='graded_commutator',cutoff=20)
 record=W.candidate_record(poly,source_hashes={'Task':sha(HERE/'generator-input-task.json'),
       'RowGaugeIndex':sha(R/'rational-gauge-v2-index.json'),'PhysicalQCoordinates':sha(R/'physical-ward-coordinate-Q.json')},cutoff=20)
 result=dict(Passed=True,Terms=len(poly),OutputWeights=record['OutputWeights'],ExactScalarInvariant=True,
      StoredHermitianComponentMetricUsed=True,GeneratorInputOrientation=True,
      Seconds=time.monotonic()-START,IncludedInPhysicalSDP=False,MomentProjectionPending=True)
 if cfg.get('LowKineticRegression'):
  g=W.P.build();basis=[g['T'],g['Y']];coeff=[]
  for p in basis:
   mon=next(m for m in p if sum(bool(z.get(m)) for z in basis)==1)
   ratio=S0.inv(p[mon]);coeff.append(Q.mul(poly.get(mon,Q.ZERO),ratio))
  replay={}
  for c,p in zip(coeff,basis):
   for m,q in p.items():S0.addto(replay,m,Q.mul(c,q))
  assert replay==poly and coeff[0]==Q.scale(coeff[1],2) and any(coeff[1])
  result.update(LowKineticWardEquals2TplusYExactly=True,Coefficients=[Q.serial(c) for c in coeff])
 record.update(ID=cfg['ID'],Family='QBracket',MultiplierGrade=cfg['MultiplierGrade'],SourceDescription=task)
 with gzip.open(S/'candidate.json.gz','wt') as f:json.dump(record,f,separators=(',',':'))
 result['CandidateSHA256']=sha(S/'candidate.json.gz');save('result.json',result)

def relay():
 buf=io.BytesIO();files=[]
 with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(S.iterdir()):
   if p.is_file():
    raw=p.read_bytes();z.writestr(p.name,raw);files.append(dict(Path=p.name,Bytes=len(raw),SHA256=hashlib.sha256(raw).hexdigest()))
 raw=buf.getvalue()
 for off in range(0,len(raw),24576):
  part=raw[off:off+24576];emit(Type='archive-chunk',Offset=off,Data=base64.b64encode(part).decode(),SHA256=hashlib.sha256(part).hexdigest())
 result=json.loads((S/'result.json').read_text()) if (S/'result.json').exists() else dict(Passed=False)
 emit(Type='complete',Passed=result['Passed'],ArchiveBytes=len(raw),ArchiveSHA256=hashlib.sha256(raw).hexdigest(),Files=files,Result=result)

if __name__=='__main__':
 emit(Type='progress',Stage='generator-input-regression-starting',Directory=str(S),PID=os.getpid(),JobID=os.environ.get('SLURM_JOB_ID'))
 try:construct()
 except Exception:
  save('error.json',dict(Error=traceback.format_exc()));relay();raise
 relay()
