"""Full exact holdouts and chart transport as batched integer Q4 products."""
import math,time

def quadratic_product(a,b):
 u=a[0]*b[0];v=a[1]*b[1];w=(a[0]+a[1])*(b[0]+b[1])
 return u+2*v,w-u-v

def q4_product(a,b):
 """Nine integer products; order is 1, sqrt(2), i, i*sqrt(2)."""
 r=quadratic_product(a[:2],b[:2]);s=quadratic_product(a[2:],b[2:])
 t=quadratic_product((a[0]+a[2],a[1]+a[3]),(b[0]+b[2],b[1]+b[3]))
 return r[0]-s[0],r[1]-s[1],t[0]-r[0]-s[0],t[1]-r[1]-s[1]

def integer_rows(rows,Q):
 from flint import fmpz_mat
 rows=[[Q.parse(q) for q in row] for row in rows];nr=len(rows);nc=len(rows[0]);assert all(len(row)==nc for row in rows)
 parts=[fmpz_mat(nr,nc) for _ in range(4)];denominators=[]
 for i,row in enumerate(rows):
  denominator=1
  for q in row:
   for value in q:
    if value:denominator=math.lcm(denominator,int(value.denominator))
  denominators.append(denominator)
  for j,q in enumerate(row):
   for u,value in enumerate(q):
    if value:parts[u][i,j]=int(value.numerator)*(denominator//int(value.denominator))
 return tuple(parts),denominators

def integer_columns(columns,Q):
 parts,denominators=integer_rows(columns,Q)
 return tuple(part.transpose() for part in parts),denominators

def finalize(engine,states,solutions,values,workers,progress,basis_coefficients):
 try:
  from .high_ward_native_q4 import regression
  from . import high_ward_parallel_tail as P
 except ImportError:
  from high_ward_native_q4 import regression
  import high_ward_parallel_tail as P
 Q,arithmetic=regression(engine.Q);assert states and len(states)==len(solutions)
 count=len(solutions[0]);assert count and all(len(s)==count for s in solutions);workers=max(1,int(workers));start=time.monotonic()
 rows={};tasks=[(si,ei) for si,state in enumerate(states) for ei in range(len(state['Extra']))];assert tasks
 P.CONTEXT=dict(Q=Q,engine=engine,states=states,basis_coefficients=basis_coefficients)
 def retain(result):
  si,ei,row=result;rows[si,ei]=row;progress('parallel-exact-extra-probe-rows',Completed=len(rows),Total=len(tasks),Workers=workers)
 progress('parallel-exact-extra-probe-rows',Completed=0,Total=len(tasks),Workers=workers)
 from flint import ctx
 previous_threads=ctx.threads;ctx.threads=1
 try:P._map(P._holdout,tasks,workers,retain)
 finally:P.CONTEXT={};ctx.threads=previous_threads
 row_seconds=time.monotonic()-start;coordinates=[{} for _ in range(count)];timings=[]
 for si,state in enumerate(states):
  began=time.monotonic();chart=state['Chart'];n=state['Dimension'];assert len(chart)==n and all(len(col)==n for col in solutions[si])
  width=len(chart[0]);assert all(len(row)==width for row in chart)
  active=[j for j in range(width) if any(any(chart[i][j]) for i in range(n))]
  extras=[rows[si,ei] for ei in range(len(state['Extra']))]
  combined=extras+[[chart[i][j] for i in range(n)] for j in active]
  progress('integer-tail-pack',Grade=state['Grade'],Rows=len(combined),Sources=count,Workers=workers)
  left,left_den=integer_rows(combined,Q);right,right_den=integer_columns(solutions[si],Q);packed=time.monotonic()
  progress('integer-tail-nine-products',Grade=state['Grade'],Rows=len(combined),Sources=count,Workers=workers)
  product=q4_product(left,right);multiplied=time.monotonic()
  for ei,mon in enumerate(state['Extra']):
   for column in range(count):
    expected=Q.parse(values[mon][column]);denominator=left_den[ei]*right_den[column]
    for u,value in enumerate(expected):
     assert int(product[u][ei,column])*int(value.denominator)==denominator*int(value.numerator),('Exact integer holdout failed',state['Grade'],column,ei,u)
  replayed=time.monotonic();offset=len(extras)
  progress('integer-tail-coordinate-unpack',Grade=state['Grade'],Coordinates=len(active),Sources=count,Workers=workers)
  for position,j in enumerate(active):
   row=offset+position
   for column in range(count):
    denominator=left_den[row]*right_den[column];q=tuple(Q.F(product[u][row,column],denominator) for u in range(4))
    if not any(q):continue
    key=state['Offset']+j;value=Q.add(coordinates[column].get(key,Q.ZERO),q)
    if any(value):coordinates[column][key]=value
    else:coordinates[column].pop(key,None)
  timings.append(dict(Grade=state['Grade'],ActiveCoordinates=len(active),ExtraProbeRows=len(extras),
   PackSeconds=packed-began,IntegerProductSeconds=multiplied-packed,ExactHoldoutSeconds=replayed-multiplied,
   OutputConversionSeconds=time.monotonic()-replayed,Seconds=time.monotonic()-began))
 raw=[[[j,[str(v) for v in q[p:p+2]]] for j,q in sorted(column.items()) if any(q[p:p+2])] for column in coordinates for p in (0,2)]
 return raw,dict(Passed=True,ParallelPostProjectionTail=True,IntegerMatrixPostProjectionTail=True,
  AllExtraHoldoutsExactlyReplayed=True,AllFourCoefficientPartsRetained=True,AllSourceColumnsReturned=True,
  SourceColumnOrderPreserved=True,NoCoordinateOrConstraintDropped=True,NineExactIntegerProductsPerTarget=True,
  ExactRowAndColumnDenominators=True,RationalNormalizationRestoredAtArchiveBoundary=True,
  FullHomogeneousWardInputUnchanged=True,RandomizedChecksUsed=False,Workers=workers,SourceColumns=count,
  ExtraProbeRows=len(tasks),ExtraProbeChecks=len(tasks)*count,ArithmeticProof=arithmetic,
  HoldoutRowPreparationSeconds=row_seconds,TargetTimings=timings,Seconds=time.monotonic()-start)
