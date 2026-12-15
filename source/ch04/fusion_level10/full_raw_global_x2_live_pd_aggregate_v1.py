"""Aggregate original free-radius point audits without using centered dual values."""
import json,sys
from pathlib import Path
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));P=H/'global-x2-live-pd-audit-v1';G=H/'global-x2-family-v1/global-scaling-plan.json'
def aggregate_point(point,pointroot,block_paths,source):
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
 from flint import fmpq as F,fmpq_mat as M,arb,ctx
 from high_ward_active_pencil import NativeQuadratic
 from high_ward_distributed_condition import sha
 from full_raw_rechart_audit_math_v1 import load_chart
 from full_raw_global_x2_audit_math_v1 import restore_global_original_q,aggregate,objective
 import full_raw_global_x2_original_audit_base_v1 as V
 read=lambda p:json.loads(Path(p).read_text());Q=NativeQuadratic(F);plan=read(G);m=read(P/'native-ready.json')['Points'][point];snapshot=read(P/'live-states'/point/'archive-manifest.json')
 input_sha=sha(P/'native-ready.json');plan_sha=sha(G);assert len(block_paths)==348 and set(block_paths)==set(range(348)) and snapshot['Variables']==489
 assert sha(m['CoordinateChart'])==m['CoordinateChartSHA256']==plan['CoordinateChartSHA256']
 chart=load_chart(m['CoordinateChart'],F,M);assert chart['InputManifestSHA256']==m['SourceNativeManifestSHA256'] and chart['GlobalPlanSHA256']==m['SourceGlobalPlanSHA256']
 V.CFG={'NativeManifestSHA256':input_sha};native=V.vector(snapshot['VectorSources'][0]);x=restore_global_original_q(chart,native,F,M);blocks=[];reports=[]
 for bi,path in sorted(block_paths.items()):
  b=read(path);assert b['Passed'] and b['AuditComputationCompleted'] and b['Point']==point and b['BlockIndex']==bi
  assert b['NativeManifestSHA256']==input_sha and b['GlobalPlanSHA256']==plan_sha and b['CoordinateChartSHA256']==m['CoordinateChartSHA256']
  assert b['OriginalRadiusDerivativeReplayed'] and b['RadiusDerivativeVariableIndex']==489
  derivatives=[Q.ZERO]*489
  for k,q in b['DerivativeContractions']:assert 1<=k<=489 and derivatives[k-1]==Q.ZERO;derivatives[k-1]=Q.parse(q)
  item=dict(ExactCongruencePairingIdentityPassed=b['ExactCongruencePairingIdentityPassed'],DerivativeContractions=derivatives)
  item.update({k:Q.parse(q) for k,q in b['ExactScalarContributions'].items()});blocks.append(item);reports.append(b)
 sign=m['PhysicalX2Sign'];assert sign in [1,-1];result=aggregate(blocks,x,objective(sign),Q);display_checks={}
 assert result['OriginalPrimalObjective']==(F(sign)*(F(3,8)+native[-1]),F(0)),'Original x2 offset or max sign was lost'
 def display(key,q):
  bits=1536
  while True:
   ctx.prec=bits;v=arb(q[0])+arb(2).sqrt()*arb(q[1]);mid=arb(v.str(100,radius=False));resolved=bool((v-mid).abs_upper()<(arb(1)+v.abs_upper())*arb(2)**-300)
   if resolved or bits==32768:display_checks[key]=dict(EvaluationResolved=resolved,IntervalBits=bits);return v.str(100)
   bits=min(32768,2*bits)
 moment_good=all(b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') for b in reports);dual_good=all(b['OriginalDualPSDByExactCongruence'].get('PositiveSemidefiniteCertified') for b in reports)
 exact_stationarity=all(q==Q.ZERO for q in result['OriginalDualStationarityResidual']);primal_residuals=[b['OriginalGramResidual'] for b in reports]
 values={k:display(k,result[k]) for k in ['OriginalPrimalObjective','OriginalDualObjective','OriginalSignedObjectiveGap','OriginalMomentComplementarity','NativeComplementarity','OriginalPrimalLinearErrorTerm','OriginalDualLinearErrorTerm']}
 physical_primal=tuple(F(sign)*v for v in result['OriginalPrimalObjective']);physical_dual=tuple(F(sign)*v for v in result['OriginalDualObjective'])
 physical_values=dict(PrimalX2=display('PrimalX2',physical_primal),ApproximateDualX2=display('ApproximateDualX2',physical_dual))
 output=dict(Passed=True,OriginalCoordinateAuditCompleted=True,Point=point,Variables=489,PhysicalConesAudited=348,FixedR2=False,
  ExactGapIdentitiesPassed=result['ExactGapIdentitiesPassed'],OriginalEqualityResidual='0 by certified affine span with R2=81/8+27u and existential extension',
  ExactOriginalDualStationarity=exact_stationarity,OriginalDualStationarityResidual=V.norm_report(result['OriginalDualStationarityResidual']),
  OriginalMomentGramPSDAllCertified=moment_good,OriginalDualPSDAllCertified=dual_good,
  NegativeMomentBlocks=[b['BlockIndex'] for b in reports if b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],
  InconclusiveMomentBlocks=[b['BlockIndex'] for b in reports if not b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') and not b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],
  NativeXCandidatePSDAllCertified=all(b['NativeXCandidatePSD'].get('PositiveSemidefiniteCertified') for b in reports),OriginalObjectiveValues=values,
  PhysicalX2Values=physical_values,PhysicalX2Sign=sign,ScalarEvaluationChecks=display_checks,
  OriginalGramResidualL1Upper=sum((arb(r['UpperEnclosure']) for r in primal_residuals),arb(0)).str(100),
  ExactOriginalScalarValues={k:Q.serial(result[k]) for k in ['OriginalPrimalObjective','OriginalDualObjective','OriginalSignedObjectiveGap']},
  AdmittedSDPPrimalWitnessCertified=moment_good,AdmittedSDPDualWitnessCertified=dual_good and exact_stationarity,
  CertifiedAdmittedSDPX2LowerBound=point=='min-x2' and dual_good and exact_stationarity,
  CertifiedAdmittedSDPX2UpperBound=point=='max-x2' and dual_good and exact_stationarity,
  StrictDualRepairStillNeeded=not exact_stationarity,Scope='admitted finite-norm free-radius level10 SDP relaxation',
  PhysicalGroundStateExistenceNotCertified=True,PhysicalBoundCertified=False,SourceBlockReports={str(bi):str(path) for bi,path in sorted(block_paths.items())},
  InputManifestSHA256=input_sha,GlobalPlanSHA256=plan_sha,CoordinateChartSHA256=m['CoordinateChartSHA256'],RoundedTextCandidate=False,ExactDyadicCheckpointCandidate=True,LiveCheckpointNotTerminal=True,Generation=snapshot['Generation'])
 path=pointroot/'result.json';temp=path.with_suffix('.tmp');temp.write_text(json.dumps(output,separators=(',',':')));temp.replace(path);return output
