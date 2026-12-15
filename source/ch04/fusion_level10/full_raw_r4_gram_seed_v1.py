"""Replay a preserved raw K primal state into the exact Gram-entry chart."""
import gzip,hashlib,json,sys
from fractions import Fraction
from pathlib import Path

def prepare_seed(seed,m,point):
 sys.path.insert(0,str(Path(m['DataRoot'])/'science-pydeps/python-flint-0.8.0'))
 sys.path.append('/home/yangzhenb/bfss-su3-recovery-20261203/high-ward-20261209/raw-rechart-export-source-79d821dd717c')
 from flint import fmpq as F,fmpq_mat as M,arb,ctx
 from high_ward_gram_entry_chart_v1 import forward,backward
 from full_raw_live_checkpoint_decode_v1 import decode_group
 seed=Path(seed);capture=Path(m['WarmStartCaptureRoot']);read=lambda p:json.loads(Path(p).read_text());sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
 integrity=read(capture/'archive-integrity-v1.json');manifest=read(capture/point/'manifest.json');old=read(m['SourceNativeManifest'])['Points'][point]
 assert integrity['Passed'] and integrity['Results'][point]['AllMemberSHA256VerifiedOnLoginHost']
 assert sha(m['SourceNativeManifest'])==manifest['NativeInputManifestSHA256']==m['SourceNativeManifestSHA256']
 assert manifest['AllNodesArchived'] and manifest['UniqueObservedGeometry'] and old['Orders']==m['Orders'] and old['Variables']==488
 assert manifest['Generation']==m['WarmStartGeneration'] and len(m['SeedOldRowPowersByNative'])==len(m['SeedNewRowPowersByNative'])==348
 ctx.prec=1536;ctx.threads=1;grid=manifest['GridCandidates'][0];generation=manifest['Generation']
 artifact=json.loads(gzip.decompress(Path(m['CoordinateChart']).read_bytes()));assert sha(m['CoordinateChart'])==m['CoordinateChartSHA256']
 chart=dict(RationalMatrix=M([[F(v) for v in row] for row in artifact['RationalMatrix']]),RationalInverse=M([[F(v) for v in row] for row in artifact['RationalInverse']]),RowRadicalPowers=artifact['RowRadicalPowers'],ColumnRadicalPowers=artifact['ColumnRadicalPowers'])
 anchor=[tuple(F(v) for v in q) for q in artifact['AnchorOriginalQ']];powers=artifact['EntryPowersTwo'];vp=m['SeedOldVariablePowersTwo']
 exact=read(m['ExactR4LowerDualSeed']);assert sha(m['ExactR4LowerDualSeed'])==m['ExactR4LowerDualSeedSHA256']
 assert exact['Passed'] and exact['ExactUnregularizedDualStationarity'] and exact['RankOnePSDByOuterProduct'] and exact['Point']==point and m['PhysicalObjectiveSign']==1
 assert exact['ExactObjectiveSHA256']==m['OriginalRawR4ObjectiveSHA256'] and exact['GlobalPlanSHA256']==m['OriginalRawGlobalPlanSHA256']
 dx=F(exact['WarmXRegularizationAbsolute']);dypsilon=F(exact['WarmYRegularizationAbsolute']);dy={(i,j):tuple(F(v) for v in q) for i,j,q in exact['NativeDualEntries']}
 seen=set();x=None;max_old=F(0);max_new=F(0);root2=arb(2).sqrt();original_objective=read(m['OriginalRawR4Symbolic']);new_objective=read(m['ExactObjectivePath'])
 def decimal(q):
  if isinstance(q,tuple):return '0' if not any(q) else (arb(q[0])+root2*arb(q[1])).str(260,radius=False)
  return '0' if not q else arb(q).str(260,radius=False)
 def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
 def value(obj,values,radius=False):
  out=(F(0),F(0))
  for k,q in obj['Coefficients']:
   p=(F(1),F(0)) if k==0 else ((F(m['FixedR2']),F(0)) if k==489 and radius else values[k-1]);t=mul(tuple(F(v) for v in q),p);out=tuple(a+b for a,b in zip(out,t))
  return out
 for group,source in sorted(manifest['Sources'].items(),key=lambda z:int(z[0])):
  vector,arrays,corrections,proof=decode_group(source['Directory'],point,int(group),generation,m['Orders'],488,grid,F)
  assert proof['CanonicalXHash']==integrity['Results'][point]['CanonicalXHash']
  if x is None:
   x=vector;raw=[(q*(F(2)**vp[k+1]),F(0)) for k,q in enumerate(x)];shift=[tuple(a-b for a,b in zip(q,t)) for q,t in zip(raw,anchor)]
   z=[tuple(v/(F(2)**p) for v in q) for q,p in zip(forward(chart,shift,F,M),powers)]
   replay=backward(chart,[tuple(v*(F(2)**p) for v in q) for q,p in zip(z,powers)],F,M);assert replay==shift
   objective_value=value(original_objective,raw,True);assert value(new_objective,z)==objective_value,'Exact physical R4 objective changed during seed rechart'
   (seed/'x.txt').write_text('488 1\n'+'\n'.join(decimal(q) for q in z)+'\n')
  else:assert x==vector
  for bi in proof['Blocks']:
   assert bi not in seen;seen.add(bi);a=arrays['X',bi];n=m['Orders'][bi];oldrows=m['SeedOldRowPowersByNative'][bi];newrows=m['SeedNewRowPowersByNative'][bi];assert len(a)==len(oldrows)==len(newrows)==n
   factors=[F(2)**(new-old) for new,old in zip(newrows,oldrows)];correction=corrections['X',bi]*max(factors)**2;assert correction<dx/10,'Symmetrization exceeds absolute seed perturbation'
   max_old=max(max_old,max(abs(a[i][i]) for i in range(n)));max_new=max(max_new,max(abs(a[i][i]*factors[i]**2) for i in range(n)))
   with (seed/('X_matrix_'+str(bi)+'.txt')).open('w') as stream:
    stream.write(str(n)+' '+str(n)+'\n')
    for i in range(n):stream.write(' '.join(decimal(a[i][j]*factors[i]*factors[j]+(dx if i==j else F(0))) for j in range(n))+'\n')
   with (seed/('Y_matrix_'+str(bi)+'.txt')).open('w') as stream:
    stream.write(str(n)+' '+str(n)+'\n')
    for i in range(n):
     row=[]
     for j in range(n):
      q=dy.get(tuple(sorted((i,j))),(F(0),F(0))) if bi==exact['NativeDualBlock'] else (F(0),F(0));q=tuple(v/factors[i]/factors[j] for v in q)
      row.append(decimal((q[0]+(dypsilon if i==j else F(0)),q[1])))
     stream.write(' '.join(row)+'\n')
 assert seen==set(range(348)) and len(x)==488
 (seed/'block_timings').write_text('\n'.join(str(n*n*n) for n in m['Orders'])+'\n')
 proof=dict(Passed=True,Point=point,Source='same-point-preserved-K-g%d-exact-Gram-rechart'%generation,Generation=generation,Blocks=348,Variables=488,NativePrecisionBits=512,SameObjectiveAndConstraints=True,
  ExactPrimalCoordinateInverseReplayed=True,ExactPhysicalR4ObjectivePreserved=True,All348PrimalCongruencesApplied=True,ExactRankOneR4DualSeed=True,OldKDualNotReusedForNewObjective=True,
  PrimalXDiagonalRegularizationAbsolute=str(dx),DualRegularizationAbsolute=str(dypsilon),ExactBaselineLowerR4=exact['ExactBaselineLowerR4'],NativePrimalObjectiveAtWarmX=decimal(objective_value),
  OldNativeMaximumDiagonal=decimal(max_old),NewNativeMaximumDiagonal=decimal(max_new),CoordinateChartSHA256=m['CoordinateChartSHA256'],PhysicalBoundCertified=False)
 (seed/'warm-seed-proof.json').write_text(json.dumps(proof,separators=(',',':')));return proof
