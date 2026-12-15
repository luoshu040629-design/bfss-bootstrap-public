"""Reuse a proved coefficient minor and the repaired moment chart read-only."""
import gzip,hashlib,json
from pathlib import Path
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()

def prefix_field(path,key):
 """Decode an early field without loading a multi-gigabyte coefficient map."""
 import re
 path=Path(path);width=1024**2
 while True:
  with path.open('rb') as f:text=f.read(width).decode(errors='replace')
  match=re.search('"'+re.escape(key)+'"'+r'\s*:',text)
  if match:
   try:return json.JSONDecoder().raw_decode(text[match.end():].lstrip())[0]
   except ValueError:pass
  if width>=path.stat().st_size:raise ValueError('Missing or incomplete cached field '+key)
  assert width<64*1024**2,'Required metadata is not in the cached map prefix'
  width*=2

def prepare_grade(engine,grade,H):
 Q=engine.Q;R=engine.root;grade=list(grade)
 candidates=list(Path(H).glob('minor-*-complete/result.json'))+list(Path(H).glob('general-fast-minor-*-complete/result.json'))
 receipts=[p for p in candidates if read(p).get('Passed') and read(p).get('Grade')==grade and 'MinorSHA256' in read(p)]
 if not receipts:
  for p in Path(H).glob('minor-*-submission*.json'):
   d=read(p)
   if 'OutputRoot' not in d:continue
   result=Path(d['OutputRoot'])/'result.json'
   if result.is_file() and read(result).get('Passed') and read(result).get('Grade')==grade:receipts.append(result)
 assert receipts,('No completed minor for the left-side grade',grade)
 result=read(receipts[0]);path=receipts[0].parent/'minor.json';assert sha(path)==result['MinorSHA256']
 minor=read(path);assert minor['Passed'] and minor['NonzeroMinorProvesExactIndependence']
 locations=[];ops=[]
 if minor.get('DirectRepairedCaseOperators'):
  assert minor['SourceCase']['Grade']==grade and minor['InputHashes']['DirectRepairedGramCase']==minor['SourceCase']['SHA256']
  for location,op in zip(minor['Locations'],minor['Operators']):
   bi,li,ri=location;b=engine.blocks[bi];l,r=b['Rows'][li],b['Rows'][ri]
   assert all(b[k]==op['Block'][k] for k in ['Color','Spin','RepresentationDimension']) and l==op['Left'] and r==op['Right']
   locations.append(tuple(location));ops.append((b,l,r))
 else:
  hpath=R/'hermitian-entry-maps'/('-'.join(map(str,grade))+'.json');h=read(hpath)
  assert sha(hpath)==minor['InputHashes']['HermitianMap'] and h['SourceMapSHA256']==minor['InputHashes']['SourceMap']
  rawpath=R/h['SourceMap'];assert sha(rawpath)==h['SourceMapSHA256']
  entries=prefix_field(rawpath,'Entries');blocks={b['ID']:(i,b) for i,b in enumerate(engine.blocks)}
  for selected in minor['SelectedOriginalEntries']:
   e=entries[selected];bi,b=blocks[e['Block']]
   def find(prefix):return next((i,row) for i,row in enumerate(b['Rows']) if row['SectorID']==e[prefix+'SectorID'] and row['SectorRow']==e[prefix+'SectorRow'])
   li,l=find('Left');ri,r=find('Right');locations.append((bi,li,ri));ops.append((b,l,r))
 D=R/'full-generation-20261130/contact-repair-v2';index=read(D/'assembled-gram-ward-index.json')
 case=next(c for c in index['Cases'] if c['Grade']==grade);m=case['RealMoments'];assert m==minor['Dimension'] and len(ops)==m
 if minor.get('DirectRepairedCaseOperators'):assert case==minor['SourceCase']
 source=R/case['Path'];assert sha(source)==case['SHA256'];values=[[Q.ZERO]*m for _ in locations]
 if case['Format']=='sparse-real-Gram-column-jsonl-gzip':
  with gzip.open(source,'rt') as stream:
   head=json.loads(next(stream));positions={tuple(v):i for i,v in enumerate(head['Locations'])};chosen={positions[loc]:i for i,loc in enumerate(locations)}
   for line in stream:
    c=json.loads(line);j=c['Column']
    for location,q in c['Entries']:
     if location in chosen:values[chosen[location]][j]=Q.parse(q)
  for a,b in zip(values,minor['SelectedEntryHermitianCoordinates']):
   assert all(Q.serial(q)==old for q,old in zip(a,b)),'Repaired leading chart differs from completed minor'
 else:
  assert case['Format']=='low-weight-real-quantum-coefficients'
  d=read(source);g=d['Groups'][case['GroupIndex']];assert g['Grade']==grade
  positions={tuple(d['OriginalEntryOrder'][entry]):j for j,entry in enumerate(g['LeadingEntryIndices'])}
  for i,loc in enumerate(locations):
   for j in range(m):values[i][j]=Q.parse(g['LeadingCoefficients'][j][positions[loc]])
 probes=[tuple(tuple(s) for s in r['Monomial']) for r in minor['CoefficientRows']];seen=set(probes);extra=[]
 for mon in probes:
  before,phase=engine.oracle.dagger_preimage(mon)
  if before not in seen:seen.add(before);extra.append(before)
  if len(extra)==8:break
 if len(extra)<8:
  import random
  rng=random.Random(310004+sum(grade));sampler=engine.local_projection.sample
  for attempt in range(500):
   block,l,r=ops[attempt%len(ops)];sid=r['SectorID'] if l['SectorID']=='vacuum' else l['SectorID']
   metric=engine.sym.sector(sid)['OutputComponentMetricFactors'];ci=rng.randrange(len(metric['Color']));si=rng.randrange(len(metric['Spin']))
   def sample(row):return ((),(),()) if row['SectorID']=='vacuum' else sampler(row['SectorID'],row['SectorRow'],ci,si,rng)
   lm=sample(l);rm=sample(r)
   if lm is None or rm is None:continue
   lm=engine.oracle.dagger_preimage(lm)[0]
   if set(lm[2])&set(rm[2]):continue
   mon=tuple(tuple(sorted(a+b)) for a,b in zip(lm,rm))
   if mon not in seen:seen.add(mon);extra.append(mon)
   if len(extra)==8:break
 assert extra,'Independent projection holdouts are required'
 return dict(Grade=grade,Dimension=m,Matrix=[[Q.parse(q) for q in r['Coefficients']] for r in minor['CoefficientRows']],
     Probes=probes,Extra=extra,Operators=ops,Chart=values,Offset=case['CoordinateOffset'],
     Proof=dict(Grade=grade,MinorPath=str(path),MinorSHA256=sha(path),RepairedChartPath=str(source),
         RepairedChartSHA256=case['SHA256'],FullPolynomialIdentityByScalarInvarianceAndCharacterCompleteMinor=True))
