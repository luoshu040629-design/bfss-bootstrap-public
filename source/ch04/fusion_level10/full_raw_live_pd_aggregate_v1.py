import sys
from pathlib import Path
from full_raw_export_controller_v1 import read,save,sha,H,R
P=H/'full-raw-live-pd-audit-v1'
G=H/'full-raw-conditioning-v1/global-scaling-plan.json'
def aggregate_point(point,pointroot,block_paths,source):
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
 from flint import fmpq,arb,ctx
 from high_ward_active_pencil import NativeQuadratic
 from full_raw_original_audit_math import aggregate
 from full_raw_original_audit_worker_v1 import vector,norm_report
 import full_raw_original_audit_worker_v1 as W
 Q=NativeQuadratic(fmpq);m=read(P/'native-ready.json');plan=read(G);snapshot=read(P/'live-states'/point/'archive-manifest.json')
 W.CFG={'NativeManifestSHA256':sha(P/'native-ready.json')};x=vector(snapshot['VectorSources'][0]);blocks=[];reports=[]
 for bi,path in sorted(block_paths.items()):
  b=read(path);assert b['Passed'] and b['AuditComputationCompleted'] and b['Point']==point and b['BlockIndex']==bi
  derivatives=[Q.ZERO]*488
  for k,q in b['DerivativeContractions']:assert derivatives[k-1]==Q.ZERO;derivatives[k-1]=Q.parse(q)
  internal=dict(ExactCongruencePairingIdentityPassed=b['ExactCongruencePairingIdentityPassed'],DerivativeContractions=derivatives)
  internal.update({k:Q.parse(q) for k,q in b['ExactScalarContributions'].items()});blocks.append(internal);reports.append(b)
 objective=read(H/'full-raw-scaled-export-v1'/('objective-'+point.replace('.','p')+'.json'))
 result=aggregate(blocks,x,objective['Coefficients'],plan['Points'][point]['VariablePowersTwo'],Q);display_checks={}
 def display(key,q):
  bits=1536
  while True:
   ctx.prec=bits;v=arb(q[0])+arb(2).sqrt()*arb(q[1]);mid=arb(v.str(100,radius=False));resolved=bool((v-mid).abs_upper()<(arb(1)+v.abs_upper())*arb(2)**-300)
   if resolved or bits==32768:display_checks[key]=dict(EvaluationResolved=resolved,IntervalBits=bits);return v.str(100)
   bits=min(32768,2*bits)
 moment_good=all(b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') for b in reports)
 dual_good=all(b['OriginalDualPSDByExactCongruence'].get('PositiveSemidefiniteCertified') for b in reports)
 exact_stationarity=all(q==Q.ZERO for q in result['OriginalDualStationarityResidual']);primal_residuals=[b['OriginalGramResidual'] for b in reports]
 output=dict(Passed=True,OriginalCoordinateAuditCompleted=True,Point=point,Variables=488,PhysicalConesAudited=348,
  ExactGapIdentitiesPassed=result['ExactGapIdentitiesPassed'],OriginalEqualityResidual='0 by certified original-row affine span and existential extension',
  ExactOriginalDualStationarity=exact_stationarity,OriginalDualStationarityResidual=norm_report(result['OriginalDualStationarityResidual']),
  OriginalMomentGramPSDAllCertified=moment_good,OriginalDualPSDAllCertified=dual_good,
  NegativeMomentBlocks=[b['BlockIndex'] for b in reports if b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],
  InconclusiveMomentBlocks=[b['BlockIndex'] for b in reports if not b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') and not b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],
  NativeXCandidatePSDAllCertified=all(b['NativeXCandidatePSD'].get('PositiveSemidefiniteCertified') for b in reports),
  OriginalObjectiveValues={k:display(k,result[k]) for k in ['OriginalPrimalObjective','OriginalDualObjective','OriginalSignedObjectiveGap','OriginalMomentComplementarity','NativeComplementarity','OriginalPrimalLinearErrorTerm','OriginalDualLinearErrorTerm']},
  ScalarEvaluationChecks=display_checks,OriginalGramResidualL1Upper=sum((arb(r['UpperEnclosure']) for r in primal_residuals),arb(0)).str(100),
  ExactOriginalScalarValues={k:Q.serial(result[k]) for k in ['OriginalPrimalObjective','OriginalDualObjective','OriginalSignedObjectiveGap']},
  AdmittedSDPPrimalWitnessCertified=moment_good,AdmittedSDPDualWitnessCertified=dual_good and exact_stationarity,
  StrictDualRepairStillNeeded=not exact_stationarity,Scope='admitted finite-norm level10 SDP relaxation',
  PhysicalGroundStateExistenceNotCertified=True,PhysicalBoundCertified=False,SourceBlockReports={str(bi):str(path) for bi,path in sorted(block_paths.items())},
  InputManifestSHA256=sha(P/'native-ready.json'),GlobalPlanSHA256=sha(G),RoundedTextCandidate=True)
 save(pointroot/'result.json',output);return output