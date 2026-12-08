"""Choose Ward-first pivot forms, then normalization, observables, Gram entries."""
import subprocess,traceback
from collections import defaultdict
from finite_form_common_v3 import *
started=time.monotonic()
try:
 manifest=read(U/'modular/manifest.json');assert manifest['Passed'] and manifest['Prime']==1000033
 exe=U/'modular/form_pivots';subprocess.run(['/usr/bin/g++','-O3','-std=c++11',str(H/'modular_form_pivots.cpp'),'-o',str(exe)],check=True)
 with (U/'modular/selection.log').open('w') as err:subprocess.run([str(exe),str(U/'modular/manifest.txt'),str(U/'modular/selected.txt')],stderr=err,check=True)
 selected=[tuple(map(int,line.split())) for line in (U/'modular/selected.txt').read_text().splitlines()];byfile=defaultdict(list)
 for k,(fi,ri,piv) in enumerate(selected):byfile[fi].append((k,ri,piv))
 exact=[None]*len(selected)
 for fi,rows in byfile.items():
  with gzip.open(manifest['Files'][fi]['ExactPath'],'rt') as stream:d=json.load(stream)
  for k,ri,piv in rows:exact[k]=dict(d['Forms'][ri],PivotColumn=piv,FileIndex=fi,RowIndex=ri)
 assert sum(r['Label'][0]=='ward' for r in exact)==1312
 assert [r['Label'] for r in exact[1312:1315]]==[['one'],['obs','R2'],['obs','K']]
 # Complete the raw moment chart only by gauges invisible to every retained form.
 piv={r['PivotColumn'] for r in exact};gauges=[j for j in range(N) if j not in piv]
 completed=exact+[dict(Label=['gauge',j],Entries=[[j,['1','0']]],PivotColumn=j) for j in gauges];assert len(completed)==N
 dumpgz(U/'basis-rows.json.gz',dict(Forms=completed))
 # Find the exact rational sqrt(2) gauge and connected solve components.
 parent=list(range(N));parity=[0]*N
 def find(i):
  if parent[i]!=i:
   root,p=find(parent[i]);parity[i]^=p;parent[i]=root
  return parent[i],parity[i]
 def union(i,j,p):
  a,x=find(i);b,y=find(j)
  if a==b:assert x^y==p,'forms do not admit a rational sqrt2 gauge'
  else:parent[b]=a;parity[b]=x^y^p
 for row in completed:
  v=[]
  for j,text in row['Entries']:
   a,b=q2(text);assert bool(a)!=bool(b),'mixed Qsqrt2 coefficient';v.append((j,int(bool(b))))
  if not v:continue
  j,p=v[0]
  for k,q in v[1:]:union(j,k,p^q)
 cp=[find(j)[1] for j in range(N)];groups=defaultdict(lambda:dict(Rows=[],Columns=[]))
 for j in range(N):groups[find(j)[0]]['Columns'].append(j)
 rp=[]
 for i,row in enumerate(completed):
  j,text=row['Entries'][0];a,b=q2(text);rp.append(cp[j]^int(bool(b)));groups[find(j)[0]]['Rows'].append(i)
 groups=list(groups.values());assert all(len(g['Rows'])==len(g['Columns']) for g in groups)
 out=dict(Passed=True,RawMoments=N,FormRank=len(exact),WardRank=1312,FreeCoordinatesBeforeFixing=len(exact)-1313,PhysicalVariables=len(exact)-1314,InvisibleMomentGaugeDimension=len(gauges),Gauges=gauges,ColumnSqrt2Powers=cp,RowSqrt2Powers=rp,Groups=groups,BasisSHA256=sha(U/'basis-rows.json.gz'),Prime=manifest['Prime'],NoPhysicalConstraintsAdded=True,FullEquivalenceCertified=False,Seconds=time.monotonic()-started)
 save(U/'coordinate-basis.json',out);print(json.dumps({k:v for k,v in out.items() if k not in ['ColumnSqrt2Powers','RowSqrt2Powers','Groups','Gauges']},indent=2),flush=True)
except BaseException:save(U/'logs/selection.error.json',dict(Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
