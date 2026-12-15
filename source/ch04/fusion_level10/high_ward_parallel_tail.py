"""Exact post-projection replay and chart transport split by source column."""
import multiprocessing,time

CONTEXT={}

def _holdout(task):
 si,ei=task;c=CONTEXT;state=c['states'][si];mon=state['Extra'][ei]
 row=c['basis_coefficients'](state,c['engine'],mon)
 assert len(row)==state['Dimension']
 return si,ei,[c['Q'].parse(q) for q in row]

def _column(index):
 c=CONTEXT;Q=c['Q'];coordinates={};replay_started=time.monotonic();replay_seconds=0.;transport_seconds=0.
 for si,state in enumerate(c['states']):
  column=[Q.parse(q) for q in c['solutions'][si][index]]
  assert len(column)==state['Dimension']
  started=time.monotonic()
  for ei,mon in enumerate(state['Extra']):
   value=Q.ZERO
   for a,b in zip(c['rows'][si,ei],column):
    if any(a) and any(b):value=Q.add(value,Q.mul(a,b))
   assert value==Q.parse(c['values'][mon][index]),('Independent exact holdout failed',state['Grade'],index,ei)
  replay_seconds+=time.monotonic()-started;started=time.monotonic()
  for coefficient,row in zip(column,c['charts'][si]):
   if not any(coefficient):continue
   for j,entry in row:
    position=state['Offset']+j;value=Q.add(coordinates.get(position,Q.ZERO),Q.mul(coefficient,entry))
    if any(value):coordinates[position]=value
    else:coordinates.pop(position,None)
  transport_seconds+=time.monotonic()-started
 rows=[[[j,[str(v) for v in q[p:p+2]]] for j,q in sorted(coordinates.items()) if any(q[p:p+2])] for p in (0,2)]
 return index,rows,dict(ReplayCPUSeconds=replay_seconds,TransportCPUSeconds=transport_seconds,ColumnCPUSeconds=time.monotonic()-replay_started)

def _map(function,tasks,workers,on_result):
 tasks=list(tasks)
 if workers==1:
  for task in tasks:on_result(function(task))
 else:
  with multiprocessing.get_context('fork').Pool(min(workers,len(tasks))) as pool:
   for result in pool.imap_unordered(function,tasks,chunksize=1):on_result(result)

def finalize(engine,states,solutions,values,workers,progress,basis_coefficients,*,native=True):
 """Keep every extra probe, field part and coordinate; return original row order."""
 global CONTEXT
 if native:
  try:from .high_ward_native_q4 import regression
  except ImportError:from high_ward_native_q4 import regression
  Q,arithmetic=regression(engine.Q)
 else:Q=engine.Q;arithmetic=dict(Passed=True,ReferenceArithmetic=True)
 assert states and len(states)==len(solutions);count=len(solutions[0]);assert count and all(len(s)==count for s in solutions)
 workers=max(1,int(workers));started=time.monotonic();rows={};charts=[]
 CONTEXT=dict(Q=Q,engine=engine,states=states,solutions=solutions,values=values,basis_coefficients=basis_coefficients,rows=rows)
 tasks=[(si,ei) for si,state in enumerate(states) for ei in range(len(state['Extra']))];assert tasks
 progress('parallel-exact-extra-probe-rows',Completed=0,Total=len(tasks),Workers=workers)
 def retain_row(result):
  si,ei,row=result;rows[si,ei]=row
  progress('parallel-exact-extra-probe-rows',Completed=len(rows),Total=len(tasks),Workers=workers)
 _map(_holdout,tasks,workers,retain_row);row_seconds=time.monotonic()-started;prepared=time.monotonic()
 for state in states:
  chart=state['Chart'];assert len(chart)==state['Dimension']
  charts.append(tuple(tuple((j,Q.parse(q)) for j,q in enumerate(row) if any(q)) for row in chart))
 CONTEXT.update(rows=rows,charts=charts);output={};timings=[];chart_seconds=time.monotonic()-prepared;columns_started=time.monotonic()
 progress('parallel-exact-holdout-and-coordinate-transport',Completed=0,Total=count,Workers=workers)
 def retain_column(result):
  index,raw,timing=result;assert index not in output;output[index]=raw;timings.append(timing)
  progress('parallel-exact-holdout-and-coordinate-transport',Completed=len(output),Total=count,Workers=workers)
 try:_map(_column,range(count),workers,retain_column)
 finally:CONTEXT={}
 assert set(output)==set(range(count))
 raw=[row for i in range(count) for row in output[i]]
 return raw,dict(Passed=True,ParallelPostProjectionTail=True,AllExtraHoldoutsExactlyReplayed=True,
  AllFourCoefficientPartsRetained=True,AllSourceColumnsReturned=True,SourceColumnOrderPreserved=True,
  NoCoordinateOrConstraintDropped=True,Workers=workers,SourceColumns=count,ExtraProbeRows=len(tasks),
  ExtraProbeChecks=len(tasks)*count,ArithmeticProof=arithmetic,HoldoutRowPreparationSeconds=row_seconds,
  SparseChartPreparationSeconds=chart_seconds,ParallelColumnSeconds=time.monotonic()-columns_started,
  ColumnReplayCPUSeconds=sum(t['ReplayCPUSeconds'] for t in timings),
  ColumnTransportCPUSeconds=sum(t['TransportCPUSeconds'] for t in timings),Seconds=time.monotonic()-started)
