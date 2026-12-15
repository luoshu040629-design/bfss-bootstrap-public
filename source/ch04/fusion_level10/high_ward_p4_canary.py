"""One exact high Q bracket from the P^4 psi auxiliary source sector."""
import base64,gzip,hashlib,importlib.util,io,json,os,shutil,sys,tempfile,time,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT'])
S=Path(tempfile.mkdtemp(prefix='su3-high-Ward-p4-'))
def emit(**d):print(json.dumps(d,separators=(',',':')),flush=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,d):(S/name).write_text(json.dumps(d,indent=2))
def progress(**d):
 save('progress.json',dict(Seconds=time.monotonic()-START,**d))
def module(name,file):
 spec=importlib.util.spec_from_file_location(name,R/file);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def construct():
 assert shutil.disk_usage(S).free>=4*1024**3, 'Insufficient node-local scratch space'
 memory=dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())
 assert int(memory['MemAvailable'].split()[0])*1024>=32*1024**3, 'Insufficient actual free RAM'
 K=module('p4_frozen_ward_kernel','ward-product-kernel-v2.py');S0=K.S;Q=S0.Q
 from source.ch04.full_color_rotation import ward as W
 kernel=K.Kernel(R);sym=kernel.symbols
 # The new explicit-hbar kernel must have exactly the legacy component
 # numbering, metric and normalization, without inheriting its global edit.
 for kind in 'xpf':
  assert W.B.action()[kind]['bar']==K.H.B.action()[kind]['bar']
  assert [tuple(c/3 for c in z) for z in W.B.action()[kind]['pair']]==K.H.B.action()[kind]['pair']
 vertices={}
 for name in ['fusion-plan.json','ward-fusion-plan.json','all-derivative-plan.json','full-ward-exception-fusion-plan.json']:
  p=R/name
  if p.is_file():
   for v in json.loads(p.read_text()).get('Vertices',[]):
    vertices[v['Group'],tuple(v['A']),tuple(v['B']),tuple(v['C'])]=v['ID']
 def coupling(group,a,b,c,index):
  zero=(0,)*len(a)
  if tuple(a)==zero:
   assert tuple(b)==tuple(c);return [(0,index,Q.ONE)]
  if tuple(b)==zero:
   assert tuple(a)==tuple(c);return [(index,0,Q.ONE)]
  return sym.vertex_component(vertices[group,tuple(a),tuple(b),tuple(c)],1,index)
 plan=json.loads((HERE/'p4-canary-task.json').read_text());task=plan['Channel'];row=plan['LeftRow']
 left=task['LeftSector'];right=task['RightSector'];spin=task['LeftSpin'];source=[]
 cc=coupling('color',task['LeftColor'],task['RightColor'],[0,0],0)
 for alpha in range(16):
  out={};ss=coupling('spin',spin,[0,0,0,1],[0,0,0,1],alpha)
  for ac,bc,c in cc:
   for ass,bs,s in ss:
    factor=Q.mul(c,s)
    l=sym.component(left,row,ac,ass);r=sym.component(right,0,bc,bs)
    for (xs,ps,fs),z in l.items():
     assert len(xs)==4 and not ps and not fs
     for (rx,rp,rf),q in r.items():
      assert not rx and not rp and len(rf)==1
      S0.addto(out,((),xs,rf),Q.mul(factor,Q.mul(z,q)))
  source.append(out);progress(Stage='building-P4-spinor-source',Components=alpha+1,Terms=sum(map(len,source)))
 components=[]
 for alpha,beta,c in coupling('spin',[0,0,0,1],[0,0,0,1],[0,0,0,0],0):
  components.append((c,kernel.generator('Q',0,alpha),source[beta]))
 progress(Stage='exact-high-Q-bracket',Components=len(components))
 poly=W.contracted_ward(components,operation='graded_commutator',cutoff=20)
 progress(Stage='checking-scalar-invariance',Terms=len(poly))
 record=W.candidate_record(poly,source_hashes={
  'Task':sha(HERE/'p4-canary-task.json'),
  'FrozenRowIndex':sha(R/'projection-manifest.json'),
  'RationalGaugeIndex':sha(R/'rational-gauge-v2-index.json'),
  'PhysicalQCoordinates':sha(R/'physical-ward-coordinate-Q.json')},cutoff=20)
 record.update(ID='P4psi-QBracket-canary',Family='QBracket',MultiplierGrade=[0,4,1],
               LeftSector=left,LeftRow=row,RightSector=right,SpeciesRelabel={'X':'P'},
               SourceGrowth='2',FiniteNormSourceUnderAdoptedTailModel=True)
 with gzip.open(S/'p4-QBracket-candidate.json.gz','wt') as f:json.dump(record,f,separators=(',',':'))
 save('result.json',dict(Passed=True,Terms=len(poly),OutputWeights=record['OutputWeights'],
      SourceComponentTerms=list(map(len,source)),CandidateSHA256=sha(S/'p4-QBracket-candidate.json.gz'),
      ExactScalarInvariant=True,LegacyComponentMetricMatched=True,Seconds=time.monotonic()-START,
      MomentProjectionPending=True,NewEqualityRankComputed=False,IncludedInPhysicalSDP=False))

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

START=time.monotonic()
if __name__=='__main__':
 emit(Type='progress',Stage='P4-canary-starting',Directory=str(S),JobID=os.environ.get('SLURM_JOB_ID'))
 try:construct()
 except Exception:
  save('error.json',dict(Error=traceback.format_exc()));relay();raise
 relay()
