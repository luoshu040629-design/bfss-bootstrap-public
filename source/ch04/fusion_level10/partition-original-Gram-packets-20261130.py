"""Repackage the existing Gram coefficients once for independent block work.

No tensor, representation framework, or mathematical coefficient is generated.
The source is read by grade once; each exact entry is copied into its original
block, preserving its original global moment coordinate and both orderings.
"""
import datetime,gzip,hashlib,json,os,time,traceback
from pathlib import Path
R=Path(__file__).resolve().parent;D=R/'full-generation-20261130';P=D/'original-Gram-packets';P.mkdir(exist_ok=True);started=time.monotonic()
def read(p):return json.loads(p.read_text())
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(n,d):
 p=P/n;t=p.with_name(p.name+'.%d.tmp'%os.getpid());t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def report(s,**kw):save('progress.json',dict(Stage=s,Time=datetime.datetime.now().isoformat(),JobID=os.environ.get('SLURM_JOB_ID'),Seconds=time.monotonic()-started,**kw))
streams={}
try:
 cfg=read(D/'global-Ward-packets-config.json')
 for n,h in cfg['Sources'].items():assert sha(R/n)==h,n
 plan=read(R/'gram-contraction-plan.json');index=read(D/'assembled-gram-ward-index.json');assert index['Passed'] and plan['BlockCount']==353 and index['RealMoments']==6654
 counts=[0]*353;columns=[set() for _ in counts];hashes=[hashlib.sha256() for _ in counts];records=[0]*353
 for bi,b in enumerate(plan['Blocks']):
  stream=gzip.open(P/('%03d.jsonl.gz.tmp'%bi),'wb',compresslevel=2);streams[bi]=stream;h=dict(Type='header',BlockIndex=bi,Block=b,GlobalOriginalRealCoordinates=6654,AssemblyIndexSHA256=sha(D/'assembled-gram-ward-index.json'));stream.write(json.dumps(h,separators=(',',':')).encode()+b'\n')
 def distribute(coordinate,entries):
  grouped={}
  for location,q in entries:
   if not any(v!='0' for v in q):continue
   bi,i,j=location;assert 0<=i<plan['Blocks'][bi]['Order'] and 0<=j<plan['Blocks'][bi]['Order'];grouped.setdefault(bi,[]).append([i,j,q])
  for bi,row in grouped.items():
   raw=json.dumps(dict(Type='column-chunk',Coordinate=coordinate,Entries=row),separators=(',',':')).encode();streams[bi].write(raw+b'\n');hashes[bi].update(raw+b'\n');counts[bi]+=len(row);records[bi]+=1;columns[bi].add(coordinate)
 low=None
 for done,case in enumerate(index['Cases'],1):
  path=R/case['Path'];offset=case['CoordinateOffset']
  if case['Format']=='low-weight-real-quantum-coefficients':
   if low is None:assert sha(path)==case['SHA256'];low=read(path)
   g=low['Groups'][case['GroupIndex']];assert g['Grade']==case['Grade'];locations=low['OriginalEntryOrder']
   for j,column in enumerate(g['QuantumCoefficients']):distribute(offset+j,((locations[k],q) for k,q in zip(g['QuantumEntryIndices'],column)))
  else:
   assert case['Format']=='sparse-real-Gram-column-jsonl-gzip' and sha(path)==case['SHA256']
   with gzip.open(path,'rt') as f:
    h=json.loads(next(f));assert h['Grade']==case['Grade'] and h['RealMoments']==case['RealMoments'];locations=h['Locations']
    for line in f:
     d=json.loads(line);assert d['Type'] in ['column','column-chunk'];distribute(offset+d['Column'],((locations[k],q) for k,q in d['Entries']))
  report('partitioning-existing-exact-Gram-coefficients',Grades=done,TotalGrades=len(index['Cases']),Nonzeros=sum(counts),Grade=case['Grade'])
 for stream in streams.values():stream.close()
 streams={};artifacts=[]
 for bi,b in enumerate(plan['Blocks']):
  path=P/('%03d.jsonl.gz'%bi);temp=P/('%03d.jsonl.gz.tmp'%bi);digest=hashlib.sha256();observed=0;count=0
  with gzip.open(temp,'rb') as f:
   h=json.loads(next(f));assert h['Block']==b
   for line in f:
    digest.update(line);d=json.loads(line);observed+=len(d['Entries']);count+=1
  assert digest.hexdigest()==hashes[bi].hexdigest() and observed==counts[bi] and count==records[bi];temp.replace(path)
  artifacts.append(dict(BlockIndex=bi,Block=b['ID'],Order=b['Order'],Path=str(path.relative_to(R)),SHA256=sha(path),NonzeroCoefficients=counts[bi],OriginalCoordinates=sorted(columns[bi]),Records=records[bi],ExactSourceRecordsReplayed=True,Bytes=path.stat().st_size))
  if bi%25==0:report('replaying-partitioned-original-Gram-packets',Blocks=bi+1,TotalBlocks=353)
 out=dict(Passed=True,Blocks=353,OriginalRows=sum(b['Order'] for b in plan['Blocks']),OriginalOrderedEntries=sum(b['Order']**2 for b in plan['Blocks']),NonzeroCoefficients=sum(counts),CompressedBytes=sum(a['Bytes'] for a in artifacts),Artifacts=artifacts,AssemblyIndexSHA256=sha(D/'assembled-gram-ward-index.json'),OriginalPlanSHA256=sha(R/'gram-contraction-plan.json'),NewTensorEvaluations=0,AllSourceRecordsReplayed=True,GlobalEqualitySubstitutionPerformed=False,Seconds=time.monotonic()-started)
 save('index.json',out);result={k:v for k,v in out.items() if k!='Artifacts'};result.update(OutputSHA256=sha(P/'index.json'));save('result.json',result);report('original-Gram-block-packets-ready',Blocks=353,Nonzeros=sum(counts));print(json.dumps(result))
except Exception:
 for stream in streams.values():stream.close()
 save('error.json',dict(Passed=False,Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
