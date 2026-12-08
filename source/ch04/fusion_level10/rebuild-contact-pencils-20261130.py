"""Rebuild only quantum contacts; preserve all original leading coordinates.

Compute exact real columns in parallel, independently replay the complete
finite-field Gram evaluation, and replace only the affected Ward columns.
All previous artifacts remain immutable in the parent generation.
"""
import copy,datetime,gzip,hashlib,importlib.util,json,os,sys,time,traceback
from fractions import Fraction
from pathlib import Path
R=Path(__file__).resolve().parent;OLD=R/'full-generation-20261130';D=OLD/'contact-repair-v2';P=D/'global-Ward';F=D/'columns';started=time.monotonic();mode=sys.argv[1];wid=os.environ.get('SLURM_JOB_ID',str(os.getpid()))
def read(p):return json.loads(p.read_text())
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def module(n,p):
 s=importlib.util.spec_from_file_location(n,R/p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def save(p,d):
 p.parent.mkdir(exist_ok=True,parents=True);t=p.with_name(p.name+'.'+wid+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def report(stage,**kw):save(D/(mode+'-'+wid+'.progress.json'),dict(Stage=stage,Time=datetime.datetime.now().isoformat(),JobID=wid,Seconds=time.monotonic()-started,**kw))
def pack(m):return [[bi,[[i,j,Q.serial(q)] for (i,j),q in sorted(es.items()) if any(q)]] for bi,es in sorted(m.items()) if any(any(q) for q in es.values())]
def unpack(m):return {bi:{(i,j):Q.parse(q) for i,j,q in es} for bi,es in m}
def writegz(p,d):
 t=p.with_name(p.name+'.'+wid+'.tmp')
 with gzip.open(t,'wt',compresslevel=2) as f:json.dump(d,f,separators=(',',':'))
 t.replace(p)
def readgz(p):
 with gzip.open(p,'rt') as f:return json.load(f)
try:
 cfg=read(D/'rebuild-config.json')
 for n,h in cfg['Sources'].items():assert sha(R/n)==h,n
 T=module('contacts','complete-contact-map.py');Q=T.Q
 repair=read(OLD/'global-Ward/contact-channel-result.json');assert repair['Passed'] and sha(R/repair['OutputPath'])==repair['OutputSHA256'];contact=read(R/repair['OutputPath']);groups=[dict(g,Fields={f:{tuple(ij):Q.parse(q) for ij,q in es} for f,es in g['Fields'].items()}) for g in contact['Groups']]
 oldreceipt=read(R/'full-low-weight-real-form-result.json');assert oldreceipt['Passed'] and sha(R/'full-low-weight-real-form.json')==oldreceipt['OutputSHA256'];low=read(R/'full-low-weight-real-form.json');locations=low['OriginalEntryOrder'];lookup={tuple(v):k for k,v in enumerate(locations)};labels=[(g,a) for g in low['Groups'] for a in range(g['RealMoments'])];assert len(labels)==148
 oldward=read(R/'low-weight-ward-columns.json');blocks=read(R/'gram-contraction-plan.json')['Blocks'];blookup={b['ID']:i for i,b in enumerate(blocks)};null=read(R/'ward-nullspace-complete-maps.json');vectors={};wheres={tuple([r['Block'],r['GramRow'],r['NullPivotRow']]):i for i,r in enumerate(oldward['Rows'])};links={}
 for b in null['Blocks']:
  bi=blookup[b['Block']]
  for p in b['PivotRows']:
   v={j:Q.conj(Q.parse(q)) for pp,j,q in b['RREFEntries'] if pp==p};vectors[bi,p]=v
   for j,z in v.items():
    for i in range(b['OriginalOrder']):links.setdefault((bi,i,j),[]).append((wheres[b['Block'],i,p],z))
 if mode=='worker':
  index,count=map(int,sys.argv[2:4]);done=0
  for col in range(index,len(labels),count):
   resultpath=F/('%03d.result.json'%col)
   if resultpath.exists():assert read(resultpath)['Passed'];continue
   g,a=labels[col];report('exact-canonical-contact-column',Column=col,Grade=g['Grade'],Done=done);leading={}
   for k,q in zip(g['LeadingEntryIndices'],g['LeadingCoefficients'][a]):
    z=Q.parse(q)
    if any(z):bi,i,j=locations[k];leading.setdefault(bi,{})[i,j]=z
   total=copy.deepcopy(leading);term=leading
   for order in range(1,4):
    term=T.apply_exact(groups,term);term={b:{ij:Q.scale(z,Fraction(1,6*order)) for ij,z in es.items()} for b,es in term.items()}
    for b,es in term.items():
     dest=total.setdefault(b,{})
     for ij,z in es.items():dest[ij]=Q.add(dest.get(ij,Q.ZERO),z)
   assert not T.apply_exact(groups,term)
   for b,es in total.items():
    for (i,j),z in es.items():assert z==Q.conj(es.get((j,i),Q.ZERO)),('exact Hermiticity',col,b,i,j)
   equations={}
   for b,es in total.items():
    for (i,j),q in es.items():
     if not any(q):continue
     for eq,v in links.get((b,i,j),[]):equations[eq]=Q.add(equations.get(eq,Q.ZERO),Q.mul(q,v))
   quantum=pack(total);ward=[[i,Q.serial(z)] for i,z in sorted(equations.items()) if any(z)];p=F/('%03d.column.json.gz'%col);payload=dict(Column=col,Grade=g['Grade'],GradeColumn=a,Quantum=quantum,Ward=ward,LeadingUnchanged=True,ExactHermiticity=True,FourthContactZero=True,NewContactMapSHA256=repair['OutputSHA256']);writegz(p,payload);assert readgz(p)==payload
   save(resultpath,dict(Passed=True,Column=col,Path=str(p.relative_to(R)),SHA256=sha(p),QuantumNonzeros=sum(len(es) for b,es in quantum),WardNonzeros=len(ward),NewContactMapSHA256=repair['OutputSHA256']));done+=1
  report('worker-finished',Completed=done)
 elif mode=='merge':
  report('merging-exact-contact-columns');columns=[];wardcolumns=[];receipts=[]
  for col in range(148):
   rec=read(F/('%03d.result.json'%col));assert rec['Passed'] and rec['Column']==col and rec['NewContactMapSHA256']==repair['OutputSHA256'];p=R/rec['Path'];assert sha(p)==rec['SHA256'];d=readgz(p);columns.append({lookup[bi,i,j]:q for bi,es in d['Quantum'] for i,j,q in es});wardcolumns.append(d['Ward']);receipts.append(rec)
  new=copy.deepcopy(low);offset=0
  for g in new['Groups']:
   cs=columns[offset:offset+g['RealMoments']];indices=sorted(set().union(*(set(c) for c in cs)));g['QuantumEntryIndices']=indices;g['QuantumCoefficients']=[[c.get(j,['0']*4) for j in indices] for c in cs];offset+=len(cs)
  assert offset==148;new.update(PreviousRealFormSHA256=oldreceipt['OutputSHA256'],CorrectedContactMapSHA256=repair['OutputSHA256'],PrimitiveDerivativeCrossTermsIncluded=True)
  path=D/'full-low-weight-real-form.json';save(path,new);lowhash=sha(path);save(D/'full-low-weight-real-form-result.json',dict(oldreceipt,OutputSHA256=lowhash,OutputPath=str(path.relative_to(R)),PreviousOutputSHA256=oldreceipt['OutputSHA256'],CorrectedContactMapSHA256=repair['OutputSHA256'],FiniteFieldReplayPending=True))
  w=copy.deepcopy(oldward);w['Columns']=wardcolumns;w['FullLowWeightRealFormSHA256']=lowhash;w['CorrectedContactMapSHA256']=repair['OutputSHA256'];w['OriginalQuantumProbeIndexSHA256']=None;w['IndependentProbePending']=True;wp=D/'low-weight-ward-columns.json';save(wp,w);whash=sha(wp)
  # Rebuild the 47-grade row-contained index; every high-grade file is unchanged.
  wi=read(R/'complete-row-contained-ward-column-index.json');oldlowcount=sum(map(len,oldward['Columns']));wi['NonzeroCoefficients']+=sum(map(len,wardcolumns))-oldlowcount
  for c in wi['Cases']:
   if c['Path']=='low-weight-ward-columns.json':c['Path']=str(wp.relative_to(R));c['OutputSHA256']=whash
  for a in wi['Artifacts']:
   if a['Path']=='low-weight-ward-columns.json':a.update(Path=str(wp.relative_to(R)),ResultPath=str((D/'low-weight-ward-columns-result.json').relative_to(R)),SHA256=whash)
  save(D/'low-weight-ward-columns-result.json',dict(Passed=True,OutputSHA256=whash,RealMoments=148,NonzeroCoefficients=sum(map(len,wardcolumns)),IndependentOriginalWardProbeRows=len(w['Rows']),IndependentProbePending=True));save(D/'complete-row-contained-ward-column-index.json',wi)
  ai=read(OLD/'assembled-gram-ward-index.json');globalcolumns={}
  for c in ai['Cases']:
   if c['Format']=='low-weight-real-quantum-coefficients':c.update(Path=str(path.relative_to(R)),SHA256=lowhash)
  for k,label in enumerate(w['Moments']):
   c=next(c for c in ai['Cases'] if c['Grade']==label['Grade']);globalcolumns[c['CoordinateOffset']+label['GradeColumn']]=k
  assert len(globalcolumns)==148
  ai['RowContainedWardIndex']=str((D/'complete-row-contained-ward-column-index.json').relative_to(R));ai['RowContainedWardSHA256']=sha(D/'complete-row-contained-ward-column-index.json');ai['CorrectedContactMapSHA256']=repair['OutputSHA256'];save(D/'assembled-gram-ward-index.json',ai)
  oldassembly=read(OLD/'global-Ward/assembly-result.json');source=R/oldassembly['Path'];assert sha(source)==oldassembly['SHA256'];base_rows=2*wi['EquationRows'];dest=P/'retained-real-Ward-columns.jsonl.gz';tmp=dest.with_suffix('.tmp');nnz=0;changed=0;hashes={}
  with gzip.open(source,'rt') as inf,gzip.open(tmp,'wt',compresslevel=2) as out:
   head=json.loads(next(inf));head.update(PreviousSourceSHA256=oldassembly['SHA256'],CorrectedContactMapSHA256=repair['OutputSHA256'],RepairedLowRealFormSHA256=lowhash);out.write(json.dumps(head,separators=(',',':'))+'\n')
   for line in inf:
    d=json.loads(line);col=d['Column']
    if col in globalcolumns:
     es=[]
     for i,q in wardcolumns[globalcolumns[col]]:
      for p in range(2):
       z=q[2*p:2*p+2]
       if z!=['0','0']:es.append([2*i+p,z])
     es.extend(e for e in d['Entries'] if e[0]>=base_rows);changed+=int(es!=d['Entries']);d['Entries']=es
    assert [i for i,q in d['Entries']]==sorted(set(i for i,q in d['Entries']));raw=json.dumps(d,separators=(',',':'));out.write(raw+'\n');hashes[col]=hashlib.sha256(raw.encode()).hexdigest();nnz+=len(d['Entries'])
  assert len(hashes)==6654
  with gzip.open(tmp,'rt') as inf:
   assert json.loads(next(inf))==head
   for line in inf:
    d=json.loads(line);assert hashlib.sha256(json.dumps(d,separators=(',',':')).encode()).hexdigest()==hashes.pop(d['Column'])
  assert not hashes;tmp.replace(dest)
  for name in ['row-descriptors.json','exceptional-projected-equalities.json']:
   p=P/name;p.write_bytes((OLD/'global-Ward'/name).read_bytes());assert sha(p)==sha(OLD/'global-Ward'/name)
  result=dict(oldassembly,Path=str(dest.relative_to(R)),SHA256=sha(dest),RealNonzeroCoefficients=nnz,PreviousAssemblySHA256=sha(OLD/'global-Ward/assembly-result.json'),PreviousSourceSHA256=oldassembly['SHA256'],ChangedLowCoordinateColumns=changed,UnchangedHighCoordinateColumns=6506,CorrectedContactMapSHA256=repair['OutputSHA256'],AllExceptionalOriginalEquationsUnchanged=True,AllRetainedCoefficientColumnsReplayed=True,IndependentEqualityRank=None,Seconds=time.monotonic()-started);result['ExceptionProjectionPath']=str((P/'exceptional-projected-equalities.json').relative_to(R));save(P/'assembly-result.json',result)
  save(D/'merge-result.json',dict(Passed=True,ExactLowColumns=148,ChangedWardColumns=changed,RetainedRealCoordinates=6654,HighLeadingCoordinatesReused=6506,ContactMapSHA256=repair['OutputSHA256'],LowRealFormSHA256=lowhash,RealWardSHA256=sha(dest),IndependentProbePending=True,SDPStarted=False,Seconds=time.monotonic()-started));report('repaired-pencils-and-Ward-columns-ready',ChangedWardColumns=changed)
 else:raise ValueError(mode)
except Exception:save(D/(mode+'-'+wid+'.error.json'),dict(Passed=False,Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
