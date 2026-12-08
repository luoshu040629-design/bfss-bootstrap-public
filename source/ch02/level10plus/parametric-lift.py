"""Lift a single symbolic system, retaining x2 and all quadratic identities."""
import hashlib,importlib.util,json,time
from pathlib import Path
r=Path(__file__).resolve().parent;NATIVE=146308;X=NATIVE+1
spec=importlib.util.spec_from_file_location('algebra',r/'incremental-algebra.py');a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
def read(p):return json.loads(Path(p).read_text())
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(p,x):
 t=p.with_suffix('.tmp');t.write_text(json.dumps(x,indent=2));t.replace(p)
def records(path):
 with Path(path).open() as f:
  for line in f:yield json.loads(line)
def expand(doc):
 out={}
 def add(m,c):
  if not c:return
  m=tuple(sorted(m));assert len(m)<=2
  if m in out:
   v=a.encode(a.add(a.decode(out[m]),a.decode(c)))
   if v:out[m]=v
   else:out.pop(m)
  else:out[m]=c
 for power,part in doc['Powers']:
  assert power in [0,1,2]
  add([X]*power,part['Constant'])
  assert len(part['Monomials'])==len(part['Coefficients'])
  for m,c in zip(part['Monomials'],part['Coefficients']):
   assert 1<=len(m)<=2 and all(isinstance(j,int) and 1<=j<=NATIVE for j in m)
   add(m+[X]*power,c)
 return out
def encode(row,index):
 pairs=sorted((index[m] if len(m)==2 else m[0],c) for m,c in row.items() if m)
 return dict(Indices=[j for j,c in pairs],Coefficients=[c for j,c in pairs],Constant=row.get((),[]))
def inverse(doc,pairs):
 row={(j,) if j<=X else pairs[j]:c for j,c in zip(doc['Indices'],doc['Coefficients'])}
 if doc['Constant']:row[()]=doc['Constant']
 return row
def main():
 start=time.time();src=r/'next/parametric';out=r/'next/parametric-lift';out.mkdir(exist_ok=True)
 assert read(r/'next/parametric-polynomial-test.json')['Passed'] and read(r/'next/parametric-lift-test.json')['Passed']
 sources=[];paths=[];pairs={(X,X)};generators=set();coordinates={X};reports=[]
 for i in range(223):
  report=read(src/('source-%03d-result.json'%i));assert report['Passed'] and report['X2Symbolic'] and report['MaximumTotalDegree']<=2
  path=src/('source-%03d.jsonl'%i);assert digest(path)==report['ExactJSONLSHA256'];paths.append((path,False))
  sources.append(dict(Rank=i,Path=str(path),SHA256=report['ExactJSONLSHA256'],Rows=report['Rows']));reports.append(report)
  if 192<=i<222:
   path=src/('source-%03d-cone.jsonl'%i);assert digest(path)==report['ConeJSONLSHA256'];paths.append((path,True))
 objective=read(src/'objective.json');assert digest(src/'objective.json')==reports[222]['ObjectiveJSONSHA256']
 def collect(doc):
  row=expand(doc)
  for m,c in row.items():
   coordinates.update(m)
   if len(m)==2:pairs.add(m)
   for rad,num,den in c:generators.update(a.factor(rad))
 for path,cone in paths:
  seq=records(path)
  if cone:next(seq)
  for doc in seq:collect(doc)
 collect(objective)
 pairs=sorted(pairs);index={m:X+1+i for i,m in enumerate(pairs)};reverse={j:m for m,j in index.items()};adjacency={}
 for i,j in pairs:adjacency.setdefault(i,set()).add(j);adjacency.setdefault(j,set()).add(i)
 relations=[dict(Index=index[m],Factors=list(m),Identity='z = product of the two listed coordinates') for m in pairs]
 save(out/'monomial-relations.json',relations);parents={};count=0;extra_count=0;seen=set();active=set();extra=out/'multiplied-equalities.jsonl'
 def root(j):
  parents.setdefault(j,j)
  while parents[j]!=j:parents[j]=parents[parents[j]];j=parents[j]
  return j
 def join(doc):
  js=doc['Indices'];assert js or not doc['Constant'],'exact constant contradiction in symbolic source'
  if js:
   first=root(js[0])
   for j in js[1:]:parents[root(j)]=first
   active.update(js)
 def line(stream,doc):stream.write(json.dumps(doc,separators=(',',':'))+'\n')
 with (out/'equations.jsonl.tmp').open('w') as stream,extra.open('w') as products:
  for source in sources:
   rows=0
   for ordinal,doc in enumerate(records(source['Path']),1):
    expanded=expand(doc);compiled=encode(expanded,index);assert inverse(compiled,reverse)==expanded
    if not expanded:continue
    line(stream,dict(SourceRank=source['Rank'],SourceRow=ordinal,**compiled));join(compiled);count+=1;rows+=1
    if any(len(m)>1 for m in expanded):continue
    support={m[0] for m in expanded if m}
    if not support:continue
    eligible=set.intersection(*(adjacency.get(j,set()) for j in support))
    for multiplier in sorted(eligible):
     multiplied={tuple(sorted(m+(multiplier,))):c for m,c in expanded.items()};new=encode(multiplied,index);assert inverse(new,reverse)==multiplied
     fingerprint=hashlib.sha256(json.dumps(new,separators=(',',':')).encode()).digest()
     if fingerprint in seen:continue
     seen.add(fingerprint);line(products,dict(Kind='exact-monomial-multiple',Multiplier=multiplier,SourceRank=source['Rank'],SourceRow=ordinal,**new));join(new);extra_count+=1
   assert rows==source['Rows']
   save(out/'progress.json',dict(Stage='symbolic-lift',Sources=source['Rank']+1,OriginalRows=count,ValidMultipliedRows=extra_count,Seconds=time.time()-start))
  products.flush()
  with extra.open() as f:
   for text in f:stream.write(text)
 (out/'equations.jsonl.tmp').replace(out/'equations.jsonl')
 cones=[]
 for rank in range(30):
  source=src/('source-%03d-cone.jsonl'%(192+rank));seq=records(source);header=next(seq);target=out/('block-%02d.jsonl'%(rank+1));lines=0
  with target.open('w') as stream:
   line(stream,dict(header,SymbolicX2Coordinate=X))
   for doc in seq:
    row=expand(doc);compiled=encode(row,index);assert inverse(compiled,reverse)==row
    line(stream,dict(I=doc['I'],J=doc['J'],**compiled));lines+=1
  assert lines==reports[192+rank]['ConeRows'];cones.append(dict(Path=str(target),SHA256=digest(target),Dimension=header['Dimension'],Rows=lines))
 save(out/'objective.json',encode(expand(objective),index));groups={}
 for j in parents:groups.setdefault(root(j),[]).append(j)
 groups=sorted((sorted(js) for js in groups.values()),key=lambda js:js[0]);lookup={j:i for i,js in enumerate(groups) for j in js}
 component_paths=[out/('component-%04d.jsonl'%i) for i in range(len(groups))];streams=[p.open('w') for p in component_paths];counts=[0]*len(groups);homogeneous=[True]*len(groups)
 try:
  for doc in records(out/'equations.jsonl'):
   js=doc['Indices'];i=lookup[js[0]];assert all(lookup[j]==i for j in js);line(streams[i],doc);counts[i]+=1;homogeneous[i]=homogeneous[i] and not doc['Constant']
 finally:
  for stream in streams:stream.close()
 components=[dict(Index=i,Coordinates=js,ColumnCount=len(js),Rows=counts[i],Homogeneous=homogeneous[i],Path=str(component_paths[i]),SHA256=digest(component_paths[i])) for i,js in enumerate(groups)]
 save(out/'components-inventory.json',components)
 mapping=dict(NativeRealCoordinates=NATIVE,X2Coordinate=X,X2SquareCoordinate=index[(X,X)],ProductCoordinates=relations,MaximumCoordinate=X+len(pairs),EqualityActiveCoordinates=sorted(active),AllSourceCoordinates=sorted(coordinates))
 save(out/'coordinate-map.json',mapping);save(out/'field.json',dict(Generators=sorted(generators)))
 result=dict(Passed=True,X2SpecializedBeforeElimination=False,OriginalRows=count,ValidMultipliedRows=extra_count,EqualityRows=count+extra_count,AuxiliaryProducts=len(pairs),X2Products=sum(X in p for p in pairs),Components=[len(js) for js in groups],ComponentInventorySHA256=digest(out/'components-inventory.json'),Cones=cones,EquationsSHA256=digest(out/'equations.jsonl'),MonomialRelationsSHA256=digest(out/'monomial-relations.json'),CoordinateMapSHA256=digest(out/'coordinate-map.json'),SourceSeals=sources,AllNonlinearProductIdentitiesRetained=True,OrdinarySDPReady=False,Seconds=time.time()-start)
 save(out/'result.json',result);print(json.dumps({k:v for k,v in result.items() if k not in ['Cones','SourceSeals']}))
if __name__=='__main__':main()
