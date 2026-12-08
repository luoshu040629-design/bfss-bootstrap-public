"""Independent physical-entry replay of the exactly proved Hermitian image.

Use the already certified metric inverse to determine coefficients from the
old exact kernel minor. Replay all original entries without a wide inverse.
The finite-field replay supplements, rather than replaces, the exact rank and
adjoint covariance proofs.
"""
import importlib.util,json,time,traceback,gzip,os
from fractions import Fraction
from pathlib import Path
R=Path(__file__).resolve().parent;start=time.monotonic();base=R/'mixed404-joint-projector';outbase=R/'full-generation-20261130';outbase.mkdir(exist_ok=True)
def module(name,file):
 s=importlib.util.spec_from_file_location(name,R/file);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
C=module('core','mixed-projector-core.py');Q=module('q4','exact-q4-v2.py');A=module('audit','verify-encoded-fusion.py');F=module('factor','block-metric-factor.py')
from flint import nmod_mat
def read(p):return json.loads(Path(p).read_text())
def progress(stage,**kw):C.save(R/'full-generation-20261130/gram-4-0-4.progress.json',dict(Stage=stage,Seconds=time.monotonic()-start,**kw))
try:
 cfg=read(R/'full-generation-20261130/config.json')
 for name,h in cfg['Sources'].items():assert C.sha(R/name)==h
 proof=read(R/'mixed404-hermitian-basis-result.json');assert proof['Passed']
 path=R/'mixed404-hermitian-basis.json';assert C.sha(path)==proof['OutputSHA256'];recipe=read(path)
 assert recipe['ExactComplexSpanPreserved'] and recipe['HermitianByExactAdjointConstruction']
 assert C.sha(base/'exact-basis.json')==recipe['OriginalBasisSHA256']
 assert C.sha(R/'mixed404-adjoint-covariance-result.json')==recipe['CovarianceProofSHA256']
 cov=read(R/'mixed404-adjoint-covariance-result.json');assert cov['Passed']
 for name,h in cov['InputHashes'].items():assert C.sha(R/name)==h
 exact=read(base/'exact-basis.json');meta=read(base/'metadata.json')
 oldprobe=read(R/'mixed404-original-probe-result.json');assert oldprobe['Passed'] and oldprobe['ExactBasisSHA256']==recipe['OriginalBasisSHA256']
 minorpath=R/'mixed404-hermitian-basis-rank-minor.json';assert C.sha(minorpath)==recipe['RankMinorSHA256'];minor=read(minorpath)
 assert minor['Passed'];p=minor['Prime'];f=A.SparseField(p).f;m=recipe['RealMoments'];n=recipe['OriginalCoordinates'];assert (p,m,n)==(1000033,1043,35885)
 inverses={1:1}
 def residue(x):
  den=int(x.denominator)%p;assert den
  if den not in inverses:inverses[den]=pow(den,p-2,p)
  return int(x.numerator)%p*inverses[den]%p
 phases=[1 if c['ComplexPhase']==0 else f.ip for c in recipe['Recipe']]
 assert all(c['ComplexPhase'] in (0,2) for c in recipe['Recipe'])
 alpha=[residue(C.fmpq(x)) for x in recipe['RationalAdjointMultipliers']];reverse=recipe['ReverseOriginalCoordinate']
 locations=[];targets=[];plan=read(R/'gram-contraction-plan.json');entries=0
 for bi,block in enumerate(plan['Blocks']):
  left=[i for i,x in enumerate(block['Rows']) if x['Grade']==meta['LeftGrade']]
  right=[i for i,x in enumerate(block['Rows']) if x['Grade']==meta['RightGrade']]
  if not left or not right:continue
  rec=read(R/'leading-integer-gram-completed'/('%03d.json'%bi));assert rec['Passed'] and rec['Prime']==p and rec['PointSeed']==2026112900
  originalpath=R/rec['Path'];assert C.sha(originalpath)==rec['OutputSHA256'];original=read(originalpath);assert original['Rows']==block['Rows']
  for i in left:
   for j in right:
    cls=recipe['OriginalDiagonalClasses'][entries];gamma=Q.embed(tuple(Fraction(int(k==cls)) for k in range(4)),f)
    targets.append(f.mul(gamma,tuple(original['Values'][i][j])));locations.append((block['ID'],i,j));entries+=1
 assert entries==n
 blookup={b['ID']:i for i,b in enumerate(plan['Blocks'])}
 gramlocations=[(blookup[bid],i,j) for bid,i,j in locations]
 expected={(bi,i,j) for bi,b in enumerate(plan['Blocks']) for i,a in enumerate(b['Rows']) for j,c in enumerate(b['Rows']) if [x+y for x,y in zip(a['Grade'],c['Grade'])]==[4,0,4]}
 assert set(gramlocations)==expected and len(set(gramlocations))==n
 outputpath=outbase/'gram-4-0-4.jsonl.gz';tmppath=outbase/('gram-4-0-4.%d.tmp'%os.getpid());nonzeros=0
 stream=gzip.open(str(tmppath),'wt',compresslevel=3)
 stream.write(json.dumps(dict(Type='header',Grade=[4,0,4],RealMoments=m,Locations=gramlocations,HermitianMap='mixed404-hermitian-basis.json',HermitianMapSHA256=proof['OutputSHA256'],HighWeightContactsExactlyZero=True),separators=(',',':'))+'\n')
 rowlookup={row:i for i,row in enumerate(minor['Rows'])};rhs=nmod_mat(m,2,p);covered=set()
 for rec,g in zip(exact['Records'],meta['Groups']):
  selected=[i for i in range(g['Start'],g['Start']+g['Rows']) if i in rowlookup]
  if not selected:continue
  opath=base/'operators'/(str(rec['Group'])+'.json');orec=read(opath.with_suffix('.receipt.json'));assert orec['Passed'] and C.sha(opath)==orec['SHA256'];op=read(opath)
  assert op['Passed'] and op['ExactFullMetricInverseIdentity'] and op['SourceMetricSHA256']==g['SHA256'] and op['GlobalGaugeSHA256']==meta['GlobalGaugeSHA256']
  v=C.fmpq_mat([list(z) for z in targets[g['Start']:g['Start']+g['Rows']]])
  if op['Method']=='kronecker':
   for key in ['A','B','AI','BI']:op[key]=C.matrix(op[key])
   op['Scale']=[C.fmpq(x) for x in op['Scale']];u=F.apply_inverse(op,v)
  else:
   assert op['Method']=='dense';u=C.matrix(op['DI'])*v
  for i in selected:
   for a in range(2):rhs[rowlookup[i],a]=residue(u[i-g['Start'],a])
   covered.add(i)
  progress('replaying-metric-inverse-on-original-data',RankRowsRead=len(covered),RankRows=m)
 assert covered==set(rowlookup)
 square=nmod_mat([[int(value)*phases[j]%p for j,value in enumerate(row)] for row in minor['Values']],p)
 assert int(square.det())==minor['DeterminantModuloPrime']*pow(f.ip,sum(c['ComplexPhase']==2 for c in recipe['Recipe']),p)%p
 coefficients=square.solve(rhs);assert square*coefficients==rhs

 nr=read(R/'ward-nullspace-complete-result.json');assert nr['Passed'] and nr['AllRowContainedWardVectorsIncluded']
 np=R/'ward-nullspace-complete-maps.json';assert C.sha(np)==nr['OutputSHA256'];null=read(np)
 cp=read(R/'complete-contact-grading-audit-result.json');assert cp['Passed'] and C.sha(R/'complete-contact-grading-audit.json')==cp['OutputSHA256']
 zero=(C.fmpq(0),)*4;one=(C.fmpq(1),)+zero[1:];imag=(zero[0],zero[1],one[0],zero[3])
 wardrows=[];where={};vectors={}
 for b in null['Blocks']:
  for pivot in b['PivotRows']:
   v={j:Q.conj(tuple(C.fmpq(x) for x in z)) for pp,j,z in b['RREFEntries'] if pp==pivot};assert v[pivot]==one
   vectors[b['Block'],pivot]=v
   for i in range(b['OriginalOrder']):
    where[b['Block'],i,pivot]=len(wardrows);wardrows.append(dict(Block=b['Block'],GramRow=i,NullPivotRow=pivot))
 links=[[(where[bid,i,pivot],v[j]) for (bb,pivot),v in vectors.items() if bb==bid and j in v] for bid,i,j in locations]
 invgamma=[]
 for cls in recipe['OriginalDiagonalClasses']:
  gamma=tuple(C.fmpq(int(k==cls)) for k in range(4))
  invgamma.append(Q.scale(Q.conj(gamma),C.fmpq(1,2 if cls%2 else 1)))
 exactalpha=[C.fmpq(x) for x in recipe['RationalAdjointMultipliers']]
 wardcolumns=[{} for _ in range(m)]
 def accumulate(row,key,z):
  row[key]=Q.add(row.get(key,zero),z)
  if not any(row[key]):del row[key]
 checked=0
 for rec,g in zip(exact['Records'],meta['Groups']):
  path=base/'moment-basis'/(str(rec['Group'])+'.json');assert C.sha(path)==rec['MomentSHA256'];a=C.read_matrix(path);size=g['Rows'];offset=g['Start'];assert a.nrows()==size and a.ncols()==m
  image=nmod_mat([[residue(a[i,j]) for j in range(m)] for i in range(size)],p)
  hermitian=nmod_mat(size,m,p);gramcolumns=[[] for _ in range(m)]
  for i in range(size):
   ii=offset+i;ri=reverse[ii]-offset;assert 0<=ri<size and reverse[reverse[ii]]==ii and alpha[ii]*alpha[reverse[ii]]%p==1
   for k,c in enumerate(recipe['Recipe']):
    j=c['OriginalImageColumn'];hermitian[i,k]=phases[k]*(int(image[i,j])+c['AdjointSign']*alpha[ii]*int(image[ri,j]))%p
    if True:
     value=a[i,j]+c['AdjointSign']*exactalpha[ii]*a[ri,j]
     if value:
      phase=one if c['ComplexPhase']==0 else imag
      coef=Q.scale(Q.mul(phase,invgamma[ii]),value)
      gramcolumns[k].append([ii,[str(x) for x in coef]])
      for eq,v in links[ii]:accumulate(wardcolumns[k],eq,Q.mul(coef,v))
  replay=hermitian*coefficients
  assert all((int(replay[i,0]),int(replay[i,1]))==targets[offset+i] for i in range(size)),('original physical coordinate replay',rec['Group'])
  for k,col in enumerate(gramcolumns):
   vals={ii:tuple(C.fmpq(x) for x in z) for ii,z in col}
   assert all(vals.get(reverse[ii],zero)==Q.conj(z) for ii,z in vals.items())
   assert all(gramlocations[reverse[ii]]==(gramlocations[ii][0],gramlocations[ii][2],gramlocations[ii][1]) for ii in range(offset,offset+size))
   nonzeros+=len(col)
   stream.write(json.dumps(dict(Type='column-chunk',Column=k,Chunk=rec['Group'],Entries=col),separators=(',',':'))+'\n')
  checked+=size;progress('replaying-all-original-physical-entries',GroupsDone=rec['Group']+1,OriginalEntriesReplayed=checked,OriginalEntries=n)
 assert checked==n
 expectedward={};actualward={}
 for value,gamma,ls in zip(targets,invgamma,links):
  physical=f.mul(value,Q.embed(gamma,f))
  for eq,v in ls:expectedward[eq]=f.add(expectedward.get(eq,(0,0)),f.mul(physical,Q.embed(v,f)))
 for k,column in enumerate(wardcolumns):
  value=tuple(int(coefficients[k,c]) for c in range(2))
  for eq,z in column.items():actualward[eq]=f.add(actualward.get(eq,(0,0)),f.mul(value,Q.embed(z,f)))
 assert all(actualward.get(eq,(0,0))==expectedward.get(eq,(0,0)) for eq in range(len(wardrows)))
 output=dict(Passed=True,Grade=[4,0,4],RealMoments=m,Rows=wardrows,
  Columns=[[[eq,[str(x) for x in z]] for eq,z in sorted(col.items())] for col in wardcolumns],
  ExactColumnContractions=True,AllOriginalRowsRetained=True,HighWeightContactsExactlyZero=True,
  IndependentOriginalWardProbeRows=len(wardrows),ProbePrime=p,ProbePointSeed=2026112900,
  PartialColumnContributionOnly=True,StandaloneWardSystem=False,DomainAdmissionPending=True,
  HermitianMapSHA256=proof['OutputSHA256'],WardNullMapSHA256=nr['OutputSHA256'],ContactGradingSHA256=cp['OutputSHA256'])
 oldreceipt=read(R/'mixed404-ward-columns-result.json');assert oldreceipt['Passed'] and C.sha(R/'mixed404-ward-columns.json')==oldreceipt['OutputSHA256']
 oldward=read(R/'mixed404-ward-columns.json');assert output['Rows']==oldward['Rows'] and output['Columns']==oldward['Columns']
 stream.close();tmppath.replace(outputpath)
 result=dict(Passed=True,Grade=[4,0,4],OriginalCoordinates=n,RealMoments=m,Prime=p,PointSeed=2026112900,OriginalPhysicalCoordinatesReplayed=checked,IndependentPhysicalReplay=True,ExactSpanAndHermiticityProofSHA256=proof['OutputSHA256'],RankMinorSHA256=proof['RankMinorSHA256'],AllOriginalEntriesCovered=True,ExactProofAndIndependentReplayComplete=True,FullLevel10Pencil=False,SDPStarted=False,Seconds=time.monotonic()-start)
 result.update(ExactColumnContractions=True,FullEquationRows=len(wardrows),
  WardNonzeroCoefficients=sum(map(len,wardcolumns)),IndependentOriginalWardProbeRows=len(wardrows),
  PartialColumnContributionOnly=True,StandaloneWardSystem=False,Path=str(outputpath.relative_to(R)),SHA256=C.sha(outputpath),OriginalEntries=n,ExactWardColumnsMatched=m,NonzeroCoefficients=nonzeros,NewTensorEvaluations=0)
except Exception:
 C.save(R/'full-generation-20261130/gram-4-0-4.result.json',dict(Passed=False,Error=traceback.format_exc(),Seconds=time.monotonic()-start));raise
C.save(R/'full-generation-20261130/gram-4-0-4.result.json',result);print(json.dumps(result))
