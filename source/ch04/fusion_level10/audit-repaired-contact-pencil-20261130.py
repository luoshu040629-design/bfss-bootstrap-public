"""Replay the rebuilt exact pencil against an independent finite-field engine."""
import datetime,hashlib,importlib.util,json,os,time,traceback
from pathlib import Path
import numpy as np
from scipy import sparse
R=Path(__file__).resolve().parent;OLD=R/'full-generation-20261130';D=OLD/'contact-repair-v2';started=time.monotonic()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def module(n,p):
 s=importlib.util.spec_from_file_location(n,R/p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def save(p,d):
 p.parent.mkdir(exist_ok=True,parents=True);t=p.with_name(p.name+'.%d.tmp'%os.getpid());t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def report(stage,**kw):save(D/'probe-progress.json',dict(Stage=stage,Time=datetime.datetime.now().isoformat(),JobID=os.environ.get('SLURM_JOB_ID'),Seconds=time.monotonic()-started,**kw))
try:
 cfg=read(D/'probe-config.json')
 for n,h in cfg['Sources'].items():assert sha(R/n)==h,n
 merged=read(D/'merge-result.json');assert merged['Passed'];repair=read(OLD/'global-Ward/contact-channel-result.json');assert repair['Passed'];data=read(R/repair['OutputPath']);assert sha(R/repair['OutputPath'])==repair['OutputSHA256'];C=module('contacts','full-contact-arithmetic.py');M=module('strict','rational-fusion-kernel-v3.py');Q=C.Q
 gate=read(R/'leading-integer-gram-final-result.json');assert gate['Passed'];prime=gate['Prime'];f=M.IntegerSparseField(prime);q=f.f;groups=[]
 for g in data['Groups']:
  scalar=Q.F(g['Weight']);groups.append(dict(g,D={k:C.F.matrix(f,v,g['Shape']) for k,v in g['Fields'].items()},Bar={k:C.F.matrix(f,v,g['Shape'],dagger=True) for k,v in g['Fields'].items()},WeightResidue=scalar.numerator*pow(scalar.denominator,prime-2,prime)%prime))
 blocks=read(R/'gram-contraction-plan.json')['Blocks'];original={};arrays={}
 for bi,b in enumerate(blocks):
  rec=read(R/'leading-integer-gram-completed'/('%03d.json'%bi));assert rec['Passed'] and sha(R/rec['Path'])==rec['OutputSHA256'];d=read(R/rec['Path']);assert d['Rows']==b['Rows'] and d['Prime']==prime and d['PointSeed']==gate['PointSeed'];v=np.asarray(d['Values'],dtype=np.int64);arrays[bi]=v;original[bi]=tuple(sparse.csr_matrix(v[:,:,i]) for i in range(2))
 terms=[original]
 for order in range(1,4):
  term=C.apply(f,groups,terms[-1]);terms.append({b:C.scale(f,v,(pow(6*order,prime-2,prime),0)) for b,v in term.items()});report('independent-modular-canonical-contacts',Order=order)
 assert all(f.zero(v) for v in C.apply(f,groups,terms[-1]).values())
 expected={};full={}
 def weight(g):return sum(x*y for x,y in zip(g,[2,4,3]))
 for bi,b in enumerate(blocks):
  v=original[bi]
  for term in terms[1:]:
   if bi in term:v=f.add(v,term[bi])
  full[bi]=np.stack([a.toarray() for a in v],axis=-1);expected[bi]=full[bi].copy()
  for i,a in enumerate(b['Rows']):
   for j,c in enumerate(b['Rows']):
    if weight(a['Grade'])+weight(c['Grade'])>14:expected[bi][i,j]=(expected[bi][i,j]-arrays[bi][i,j])%prime
 low=read(D/'full-low-weight-real-form.json');assert sha(D/'full-low-weight-real-form.json')==merged['LowRealFormSHA256'];locations=low['OriginalEntryOrder'];actual={bi:np.zeros_like(v) for bi,v in arrays.items()};values=[]
 for group in low['Groups']:
  canonical=[tuple(int(v) for v in arrays[bi][i,j]) for bi,i,j in group['CanonicalOriginalEntries']]
  for a,coefs in enumerate(group['QuantumCoefficients']):
   value=(0,0)
   for c,v in zip(group['HermitianGenerators'][a],canonical):value=q.add(value,q.mul(Q.embed(Q.parse(c),q),v))
   values.append(value)
   for k,c in zip(group['QuantumEntryIndices'],coefs):
    if c==['0']*4:continue
    bi,i,j=locations[k];actual[bi][i,j]=q.add(tuple(int(v) for v in actual[bi][i,j]),q.mul(value,Q.embed(Q.parse(c),q)))
  report('replaying-exact-real-contact-columns',Grade=group['Grade'],Columns=len(values))
 replay=0
 for bi,b in enumerate(blocks):
  assert np.array_equal(actual[bi],expected[bi]),('full corrected original Gram replay',b['ID'],np.argwhere(np.any(actual[bi]!=expected[bi],axis=2))[:5].tolist());replay+=b['Order']**2
 assert replay==199191
 ward=read(D/'low-weight-ward-columns.json');null=read(R/'ward-nullspace-complete-maps.json');lookup={b['ID']:bi for bi,b in enumerate(blocks)};vectors={}
 for b in null['Blocks']:
  for p in b['PivotRows']:vectors[b['Block'],p]={j:Q.embed(Q.conj(Q.parse(z)),q) for pp,j,z in b['RREFEntries'] if pp==p}
 target=[]
 for row in ward['Rows']:
  bi=lookup[row['Block']];v=(0,0)
  for j,z in vectors[row['Block'],row['NullPivotRow']].items():v=q.add(v,q.mul(tuple(int(x) for x in expected[bi][row['GramRow'],j]),z))
  target.append(v)
 got=[(0,0)]*len(target)
 for value,column in zip(values,ward['Columns']):
  for i,z in column:got[i]=q.add(got[i],q.mul(value,Q.embed(Q.parse(z),q)))
 assert got==target
 index=[]
 for bi,b in enumerate(blocks):
  path=D/'quantum-probe'/('%03d.json'%bi);save(path,dict(BlockIndex=bi,ID=b['ID'],Rows=b['Rows'],Prime=prime,PointSeed=gate['PointSeed'],Values=full[bi].tolist(),CorrectedContactMapSHA256=repair['OutputSHA256']));index.append(dict(BlockIndex=bi,Path=str(path.relative_to(R)),SHA256=sha(path)))
 save(D/'quantum-probe-index.json',dict(Artifacts=index,Prime=prime,PointSeed=gate['PointSeed']));result=dict(Passed=True,AllOriginalGramEntriesReplayed=replay,AllRowContainedWardRowsReplayed=len(target),Prime=prime,PointSeed=gate['PointSeed'],ExactRealCoordinates=148,RetainedOriginalCoordinates=6654,CorrectedContactMapSHA256=repair['OutputSHA256'],LowRealFormSHA256=merged['LowRealFormSHA256'],QuantumProbeIndexSHA256=sha(D/'quantum-probe-index.json'),IndependentCoefficientEvaluation=True,PhysicalStateClaimed=False,Seconds=time.monotonic()-started);save(D/'probe-result.json',result);report('all-repaired-entries-replayed',Passed=True);print(json.dumps(result))
except Exception:save(D/'probe-error.json',dict(Passed=False,Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
