"""One common-prime projection for scheduling; never an exact SDP input."""
import hashlib,json,os,time
from pathlib import Path
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for data in iter(lambda:stream.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def transport_modular(columns,chart,field):
 """Native modular multiplication of the full chart in four embeddings."""
 from flint import nmod_mat
 n=len(chart);width=len(chart[0]) if n else 0;count=len(columns);p=field.p
 assert n and width and all(len(row)==width for row in chart) and all(len(col)==n for col in columns)
 fixed=[[field.parse(q) for q in row] for row in chart];vectors=[[field.parse(q) for q in col] for col in columns];products=[]
 for u in range(4):
  left=nmod_mat([[fixed[i][j][u] for i in range(n)] for j in range(width)],p)
  right=nmod_mat([[vectors[k][i][u] for k in range(count)] for i in range(n)],p);products.append(left*right)
 return [{j:field.coefficients(tuple(int(products[u][j,k]) for u in range(4))) for j in range(width)
          if any(int(products[u][j,k]) for u in range(4))} for k in range(count)]
def replay_modular(matrix,rhs,solved,field):
 from flint import nmod_mat
 n=len(matrix);count=len(rhs);fixed=[[field.parse(q) for q in row] for row in matrix]
 values=[[field.parse(q) for q in col] for col in solved]
 for u in range(4):
  left=nmod_mat([[fixed[i][j][u] for j in range(n)] for i in range(n)],field.p)
  right=nmod_mat([[values[k][i][u] for k in range(count)] for i in range(n)],field.p)
  expected=nmod_mat([[field.parse(rhs[k][i])[u] for k in range(count)] for i in range(n)],field.p)
  assert left*right==expected,'Single-prime M*c=v replay failed'
def project(function,states,workers,progress,prime,source_identity):
 try:
  from .high_ward_modular_left import FourSplitField,ModularBoundaryFactory
  from .high_ward_modular_boundary_batch import parallel_values
  from .high_ward_crt_projection import MatrixPlan,InverseCache,prime64
  from .high_ward_modular_rhs_cache import ModularRHSCache
 except ImportError:
  from high_ward_modular_left import FourSplitField,ModularBoundaryFactory
  from high_ward_modular_boundary_batch import parallel_values
  from high_ward_crt_projection import MatrixPlan,InverseCache,prime64
  from high_ward_modular_rhs_cache import ModularRHSCache
 from finite_field import sqrt_mod
 from flint import ctx
 started=time.monotonic();assert prime64(prime) and prime%8==1
 field=FourSplitField(prime,sqrt_mod(2,prime),sqrt_mod(-1,prime));cache=InverseCache();plans=[MatrixPlan(s['Matrix'],function.Q,cache) for s in states]
 # Reject an unsuitable common prime before spending time on the RHS.
 ctx.threads=max(1,workers)
 for state,plan in zip(states,plans):
  progress('checking-common-prime-target-minor',Prime=prime,Grade=state['Grade'],Dimension=state['Dimension'])
  plan.solve([[field.ZERO]*plan.n],field)
 ctx.threads=1
 probes=list(dict.fromkeys(m for s in states for m in s['Probes']));identity=dict(Algorithm='single-common-prime-Ward-projection-v1',Sources=function.selected,
  Grade=function.grade,Targets=probes,TargetProofs=[s['Proof'] for s in states],SourceSHA256=source_identity)
 path=Path(os.environ['WARD_OUTPUT_ROOT'])/'modular-rhs-cache.sqlite3';disk=ModularRHSCache(path,identity,field);values={};loaded=0
 try:
  for mon in probes:
   old=disk.get(mon)
   if old is not None:values[mon]=old;loaded+=1
  missing=[m for m in probes if m not in values]
  modular=ModularBoundaryFactory(function)(field)
  values.update(parallel_values(modular,missing,workers,progress,'single-prime-typed-modular-RHS-only',on_result=disk.put) if missing else {})
  modular.O.clear();identity_hash=disk.identity_hash
 finally:disk.close()
 count=len(function.selected);coordinates=[{} for _ in range(count)];orders=[];ctx.threads=max(1,workers)
 for state,plan in zip(states,plans):
  progress('single-prime-native-coordinate-solve',Prime=prime,Grade=state['Grade'],Dimension=state['Dimension'])
  rhs=[[values[mon][i] for mon in state['Probes']] for i in range(count)];solved=plan.solve(rhs,field);replay_modular(state['Matrix'],rhs,solved,field)
  moved=transport_modular(solved,state['Chart'],field);orders.append(state['Dimension'])
  for i,row in enumerate(moved):
   for j,q in row.items():
    coordinate=state['Offset']+j;old=coordinates[i].get(coordinate,(0,0,0,0));total=tuple((a+b)%prime for a,b in zip(old,q))
    if any(total):coordinates[i][coordinate]=total
    else:coordinates[i].pop(coordinate,None)
 rows=[[[j,list(q[part:part+2])] for j,q in sorted(row.items()) if any(q[part:part+2])] for row in coordinates for part in [0,2]]
 proof=dict(Passed=True,SingleCommonPrimeOnly=True,Prime=prime,SquareRoot2=field.root2,SquareRootMinusOne=field.imaginary,Orders=orders,
  AllFourEmbeddingsReplayed=True,FullModularMatrixReplay=True,NativeModularChartTransport=True,SourceProducts=count,RealRows=len(rows),
  NewProbeEvaluations=len(probes)-loaded,ResumedProbeEvaluations=loaded,RHSCachePath=str(path),RHSCacheSHA256=sha(path),RHSCacheIdentitySHA256=identity_hash,
  AdaptiveCRTUsed=False,ExactRHSProviderCalled=False,ExactEquationsCertified=False,FinalSDPInput=False,NoRowsDeletedBySinglePrime=True,Seconds=time.monotonic()-started)
 return rows,proof
