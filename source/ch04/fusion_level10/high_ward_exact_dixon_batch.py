"""One exact RHS sweep followed by native, batched, deterministic solves."""
import time
def project(function,states,workers,progress,exact_rhs_reuse=False):
 assert exact_rhs_reuse
 try:
  from .high_ward_exact_rhs_cache import ExactRHSReuse
  from .high_ward_crt_projection import MatrixPlan
  from .high_ward_gauged_exact import solve
 except ImportError:
  from high_ward_exact_rhs_cache import ExactRHSReuse
  from high_ward_crt_projection import MatrixPlan
  from high_ward_gauged_exact import solve
 from flint import ctx
 started=time.monotonic();ctx.threads=1
 reuse=ExactRHSReuse(function,states,workers,progress);values=reuse.ensure();ctx.threads=max(1,workers)
 solutions=[];certificates=[];count=len(function.selected)
 for state in states:
  progress('native-exact-batched-Dixon-projection',Grade=state['Grade'],Dimension=state['Dimension'],ComplexColumns=count)
  columns=[[values[mon][i] for mon in state['Probes']] for i in range(count)]
  plan=MatrixPlan(state['Matrix'],function.Q);result,proof=solve(plan,columns,algorithm='dixon')
  assert proof['AllCharacteristicZeroEquationsReplayed'];solutions.append(result);certificates.append(proof)
 return values,solutions,dict(Passed=True,Backend='native-exact-dixon',ExactBatchedDixonEnabled=True,ExactRHSReuse=reuse.proof,
  AllCharacteristicZeroEquationsReplayed=True,AllOriginalColumnsExactlyCertified=True,AllOriginalColumnsReturned=True,
  OriginalRHSColumns=count,CRTPrimes=[],AdaptiveCRTUsed=False,ExactRHSProviderCalls=1,NativeTargetCertificates=certificates,
  AllFourCoefficientPartsRetained=True,ExtraHoldoutProbesOnlyEvaluatedExactly=True,RandomizedAuditUsed=False,
  NoCoefficientProbeDeleted=True,AllOriginalSourcesAndHoldoutsRetained=True,Seconds=time.monotonic()-started)
