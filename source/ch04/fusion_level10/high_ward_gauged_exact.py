"""Deterministic batched Q4 solves/replays using proved rational gauges.

This is an opt-in comparison backend. Every original matrix equation is
checked; no coefficient probe or contact condition is removed.
"""
import time

def native(value):
 from flint import fmpq
 return value if isinstance(value,fmpq) else fmpq(str(value))

def pack_gauged(plan,columns,solutions=None):
 from flint import fmpq_mat
 assert plan.gauges is not None
 n=plan.n;count=len(columns);assert count and all(len(c)==n for c in columns)
 left=fmpq_mat([[native(a) for a in row] for row in plan.rational]);right=fmpq_mat(n,4*count)
 Q=plan.Q
 for k,column in enumerate(columns):
  for i,q in enumerate(column):
   for u,a in enumerate(Q.mul(plan.row_inverse[i],q)):right[i,4*k+u]=native(a)
 if solutions is None:return left,right
 assert len(solutions)==count and all(len(c)==n for c in solutions)
 # M = D_row A D_col, hence A*(D_col*x) = D_row^-1*b.
 gamma=[Q.parse([int(i==j) for i in range(4)]) for j in range(4)]
 forward=[gamma[j] for j in plan.gauges[1]];solved=fmpq_mat(n,4*count)
 for k,column in enumerate(solutions):
  for i,q in enumerate(column):
   for u,a in enumerate(Q.mul(forward[i],q)):solved[i,4*k+u]=native(a)
 return left,right,solved

def replay(plan,columns,solutions):
 """An exact identity after invertible row/column changes of coordinates."""
 if plan.gauges is None:return plan.exact_replay(columns,solutions)
 left,right,solved=pack_gauged(plan,columns,solutions)
 return left*solved==right

def solve(plan,columns,algorithm='dixon'):
 from flint import fmpq_mat
 try:from .high_ward_q4_linear import faithful
 except ImportError:from high_ward_q4_linear import faithful
 assert algorithm in ['dixon','fflu',None]
 started=time.monotonic();n=plan.n;count=len(columns);Q=plan.Q
 assert count and all(len(col)==n for col in columns)
 if plan.gauges is not None:
  left,right=pack_gauged(plan,columns);order=n;native_rhs=4*count
 else:
  left=faithful(plan.matrix);right=fmpq_mat(4*n,count);order=4*n;native_rhs=count
  for k,column in enumerate(columns):
   for i,q in enumerate(column):
    for u,a in enumerate(q):right[4*i+u,k]=native(a)
 packed=time.monotonic();solution=left.solve(right,algorithm=algorithm);solved=time.monotonic()
 assert left*solution==right,'Batched native exact solve residual'
 replayed=time.monotonic()
 if plan.gauges is not None:
  result=[[Q.mul(plan.col_inverse[i],Q.parse([str(solution[i,4*k+u]) for u in range(4)])) for i in range(n)] for k in range(count)]
 else:result=[[Q.parse([str(solution[4*i+u,k]) for u in range(4)]) for i in range(n)] for k in range(count)]
 return result,dict(Passed=True,Algorithm=algorithm or 'FLINT-default',OriginalOrder=n,RationalSolveOrder=order,
  ComplexRightHandSides=count,NativeRationalRightHandSides=native_rhs,SingleBatchedSolve=True,
  ExactRowColumnGaugesUsed=plan.gauges is not None,AllFourCoefficientPartsRetained=True,
  AllCharacteristicZeroEquationsReplayed=True,RandomizedAuditUsed=False,ProductionPromoted=False,
  PackSeconds=packed-started,SolveSeconds=solved-packed,ExactReplaySeconds=replayed-solved,Seconds=time.monotonic()-started)
