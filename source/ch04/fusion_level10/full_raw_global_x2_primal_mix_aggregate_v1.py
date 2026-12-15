"""One common affine candidate from blockwise PSD mixture certificates."""
import json,sys
from pathlib import Path
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));P=H/'global-x2-live-pd-audit-v1';G=H/'global-x2-family-v1/global-scaling-plan.json'
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
def aggregate_point(point,pointroot,paths,source):
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
 from flint import fmpq as F,fmpq_mat as M,arb,ctx
 from high_ward_distributed_condition import sha
 from full_raw_primal_mix_math_v1 import common_mix_weights
 from full_raw_rechart_audit_math_v1 import load_chart
 from full_raw_global_x2_audit_math_v1 import restore_global_original_q
 import full_raw_global_x2_original_audit_base_v1 as V
 read=lambda p:json.loads(Path(p).read_text());m=read(P/'native-ready.json')['Points'][point];snapshot=read(P/'live-states'/point/'archive-manifest.json');input_sha=sha(P/'native-ready.json');plan_sha=sha(G)
 assert set(paths)==set(range(348)) and snapshot['Generation']==8 and snapshot['InputManifestSHA256']==input_sha
 reports=[]
 for bi,path in sorted(paths.items()):
  b=read(path);assert b['Passed'] and b['Point']==point and b['BlockIndex']==bi and b['Generation']==8
  assert b['InputManifestSHA256']==input_sha and b['GlobalPlanSHA256']==plan_sha and b['CoordinateChartSHA256']==m['CoordinateChartSHA256']
  assert b['AnchorCoordinatesExactlyMatched'] and b['AnchorStrictPSDProofReused'] and b['AnchorRadiusU']=='0'
  t=F(b['T']);assert 0<=t<=1
  if t<1:assert b['PSD']['PositiveSemidefiniteCertified']
  reports.append(b)
 t,coefficients=common_mix_weights([b['T'] for b in reports],F)
 V.CFG={'NativeManifestSHA256':input_sha};native=V.vector(snapshot['VectorSources'][0]);assert len(native)==489
 mixed=[(1-t)*v for v in native];chart=load_chart(m['CoordinateChart'],F,M)
 assert sha(m['CoordinateChart'])==m['CoordinateChartSHA256'] and chart['InputManifestSHA256']==m['SourceNativeManifestSHA256'] and chart['GlobalPlanSHA256']==m['SourceGlobalPlanSHA256']
 q=restore_global_original_q(chart,mixed,F,M);x2=F(3,8)+mixed[-1];assert q[-1]==(mixed[-1],F(0));ctx.prec=1536
 pointroot.mkdir(parents=True,exist_ok=True)
 candidate=pointroot/'recovered-native-candidate.json';candidate.write_text(json.dumps(dict(Variables=489,NativeVariables=[str(v) for v in mixed],OriginalFieldVariables=[[str(a),str(b)] for a,b in q],T=str(t),PhysicalX2=str(x2)),separators=(',',':')))
 output=dict(Passed=True,Point=point,SourceGeneration=8,LiveCheckpointNotTerminal=True,OriginalPrimalPSDRecoveryCompleted=True,AdmittedSDPPrimalWitnessCertified=True,
  All348OriginalMomentGramPSDCertified=True,All348ShareOneGlobalAffineCandidate=True,CommonMixT=str(t),NontrivialRecovery=t<1,
  PhysicalX2Exact=str(x2),PhysicalX2Display=arb(x2).str(80),BaselineAnchorX2='3/8',RecoveredCandidate=str(candidate),RecoveredCandidateSHA256=sha(candidate),
  OriginalEqualityResidual='0 by unchanged certified free-radius affine span',Proof='For every block, global t is the exact convex combination of its certified local t and the same strict .375 anchor',
  LocalT={str(bi):b['T'] for bi,b in enumerate(reports)},BlockConvexAnchorCoefficients=[str(a) for a in coefficients],SourceBlockReports={str(bi):str(path) for bi,path in sorted(paths.items())},
  MinOptimumUpperBoundFromAdmittedPrimalWitness=point=='min-x2',MaxOptimumLowerBoundFromAdmittedPrimalWitness=point=='max-x2',
  CertifiedAdmittedSDPX2LowerBound=False,CertifiedAdmittedSDPX2UpperBound=False,DualStationarityNotRepaired=True,PhysicalGroundStateExistenceNotCertified=True,PhysicalBoundCertified=False,
  InputManifestSHA256=input_sha,GlobalPlanSHA256=plan_sha,CoordinateChartSHA256=m['CoordinateChartSHA256'],NoConstraintsDeleted=True,NativeSolversUnchanged=True)
 (pointroot/'result.json').write_text(json.dumps(output,separators=(',',':')));return output
