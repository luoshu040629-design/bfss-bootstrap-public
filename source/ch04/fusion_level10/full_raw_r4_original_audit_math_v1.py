"""Bind every original-coordinate audit to its actual signed R4 objective."""
import copy,gzip,json,sys
from pathlib import Path
from full_raw_export_controller_v1 import H,R,read,save,sha

def blueprint(rec,dest):
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
 from flint import fmpq as F,fmpq_mat as M
 from high_ward_gram_entry_chart_v1 import transform_rows
 point=rec['Point'];native=Path(rec['NativeManifest']);assert sha(native)==rec['NativeManifestSHA256'];top=read(native);m=top['Points'][point]
 assert top['Passed'] and top['All348PhysicalConesAccountedFor'] and m['Variables']==488 and m['Blocks']==348 and m['PrecisionBits']==512 and m['Observable']=='R4'
 planpath=Path(m['GlobalScalingPlanPath']);assert sha(planpath)==m['GlobalScalingPlanSHA256'];plan=read(planpath);pp=plan['Points'][point];sign=m['PhysicalObjectiveSign'];assert sign in [1,-1] and sign==rec['PhysicalObjectiveSign']
 objpath=Path(m['ExactObjectivePath']);assert sha(objpath)==m['ExactObjectiveSHA256'];nativeobj=read(objpath);raw={};r2=F(m['FixedR2']);symbolic=read(H/'full-raw-chart-v1-complete/objective-R4-symbolic.json')
 assert symbolic['Observable']=='R4' and symbolic['RadiusIsPhysicalR2'] and symbolic['ExactPhysicalObjectivePreserved']
 for k,pair in symbolic['Coefficients']:
  factor=F(sign)
  if k==489:k=0;factor*=r2
  q=tuple(F(v)*factor for v in pair);old=raw.get(k,(F(0),F(0)));raw[k]=tuple(a+b for a,b in zip(old,q))
 raw={k:q for k,q in raw.items() if any(q)};gram=bool(m.get('CoordinateChart'));ap=copy.deepcopy(plan);ap['Points']={point:copy.deepcopy(pp)}
 if gram:
  chartpath=Path(m['CoordinateChart']);assert sha(chartpath)==m['CoordinateChartSHA256'];artifact=json.loads(gzip.decompress(chartpath.read_bytes()))
  chart=dict(RationalMatrix=M([[F(v) for v in row] for row in artifact['RationalMatrix']]),RationalInverse=M([[F(v) for v in row] for row in artifact['RationalInverse']]),RowRadicalPowers=artifact['RowRadicalPowers'],ColumnRadicalPowers=artifact['ColumnRadicalPowers'])
  expected=transform_rows(chart,[raw],[tuple(F(v) for v in q) for q in artifact['AnchorOriginalQ']],artifact['EntryPowersTwo'],F,M)[0]
  original=read(m['OriginalRawGlobalPlan']);ap['ChartSHA256']=original['ChartSHA256'];assert pp['VariablePowersTwo']==[0]*489
 else:expected={k:tuple(v*(F(2)**pp['VariablePowersTwo'][k]) for v in q) for k,q in raw.items()}
 compiled={k:tuple(F(v) for v in q) for k,q in nativeobj['Coefficients'] if any(F(v) for v in q)};assert expected==compiled,'Wrong physical R4 sign, radius, variable powers, or inverse chart'
 dest=Path(dest);dest.mkdir(parents=True,exist_ok=True);auditplan=dest/'audit-scaling-plan.json';ap.update(Passed=True,Variables=488,OriginalNativeScalingPlanSHA256=sha(planpath),AuditOnlyPlan=True)
 if auditplan.exists():assert read(auditplan)==ap
 else:save(auditplan,ap)
 proof=dict(Passed=True,Point=point,PhysicalObjectiveSign=sign,FixedR2=str(r2),Variables=488,PhysicalCones=348,NativeManifest=str(native),NativeManifestSHA256=sha(native),NativeScalingPlan=str(planpath),NativeScalingPlanSHA256=sha(planpath),
  AuditPlan=str(auditplan),AuditPlanSHA256=sha(auditplan),ExactObjectivePath=str(objpath),ExactObjectiveSHA256=sha(objpath),SignedRawR4Objective=[[k,list(map(str,q))] for k,q in sorted(raw.items())],
  NativeObjective=[[k,list(map(str,q))] for k,q in sorted(compiled.items())],GramEntryCoordinates=gram,CoordinateChart=m.get('CoordinateChart'),CoordinateChartSHA256=m.get('CoordinateChartSHA256'),
  ExactR4ObjectiveReplayPassed=True,NoKObjectiveCertificationReused=True,NoScientificManifestModified=True)
 save(dest/'blueprint.json',proof);return proof

def aggregate(proof,pointroot,block_paths,snapshot):
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
 from flint import fmpq as F,fmpq_mat as M,arb,ctx
 from high_ward_active_pencil import NativeQuadratic
 from full_raw_rechart_audit_math_v1 import load_chart,restore_original_q,aggregate as combine
 from high_ward_exact_direction_psd_v1 import mul
 import full_raw_radius_original_audit_worker_v1 as V
 Q=NativeQuadratic(F);point=proof['Point'];plan=read(proof['AuditPlan']);assert sha(proof['NativeManifest'])==proof['NativeManifestSHA256'] and sha(proof['AuditPlan'])==proof['AuditPlanSHA256']
 V.CFG={'NativeManifestSHA256':proof['NativeManifestSHA256']};native=V.vector(snapshot['VectorSources'][0])
 if proof['GramEntryCoordinates']:x=restore_original_q(load_chart(proof['CoordinateChart'],F,M),native,F,M)
 else:x=[(q*(F(2)**plan['Points'][point]['VariablePowersTwo'][k+1]),F(0)) for k,q in enumerate(native)]
 assert len(block_paths)==348 and set(block_paths)==set(range(348));blocks=[];reports=[]
 for bi,path in sorted(block_paths.items()):
  b=read(path);assert b['Passed'] and b['AuditComputationCompleted'] and b['BlockIndex']==bi and b['Point']==point and b['Observable']=='R4'
  assert b['NativeManifestSHA256']==proof['NativeManifestSHA256'] and b['GlobalPlanSHA256']==proof['AuditPlanSHA256'] and b['ExactR4ObjectiveSHA256']==proof['ExactObjectiveSHA256']
  derivatives=[Q.ZERO]*488
  for k,q in b['DerivativeContractions']:assert derivatives[k-1]==Q.ZERO;derivatives[k-1]=Q.parse(q)
  item=dict(ExactCongruencePairingIdentityPassed=b['ExactCongruencePairingIdentityPassed'],DerivativeContractions=derivatives);item.update({k:Q.parse(q) for k,q in b['ExactScalarContributions'].items()});blocks.append(item);reports.append(b)
 result=combine(blocks,x,proof['SignedRawR4Objective'],Q);nativevalue=Q.ZERO
 for k,q in proof['NativeObjective']:nativevalue=Q.add(nativevalue,Q.scale(Q.parse(q),F(1) if not k else native[k-1]))
 assert nativevalue==result['OriginalPrimalObjective'],'Exact physical/native R4 objective mismatch'
 checks={}
 def display(key,q):
  bits=1536
  while True:
   ctx.prec=bits;v=arb(q[0])+arb(2).sqrt()*arb(q[1]);mid=arb(v.str(100,radius=False));resolved=bool((v-mid).abs_upper()<(arb(1)+v.abs_upper())*arb(2)**-300)
   if resolved or bits==32768:checks[key]=dict(EvaluationResolved=resolved,IntervalBits=bits);return v.str(100)
   bits=min(32768,2*bits)
 moment=all(b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') for b in reports);dual=all(b['OriginalDualPSDByExactCongruence'].get('PositiveSemidefiniteCertified') for b in reports);stationary=all(q==Q.ZERO for q in result['OriginalDualStationarityResidual']);sign=proof['PhysicalObjectiveSign']
 output=dict(Passed=True,OriginalCoordinateAuditCompleted=True,Point=point,Observable='R4',Variables=488,PhysicalConesAudited=348,FixedR2=proof['FixedR2'],PhysicalObjectiveSign=sign,ExactGapIdentitiesPassed=result['ExactGapIdentitiesPassed'],
  ExactPhysicalR4ObjectiveReplayed=True,NoKObjectiveCertificationReused=True,ExactOriginalDualStationarity=stationary,OriginalDualStationarityResidual=V.norm_report(result['OriginalDualStationarityResidual']),
  OriginalMomentGramPSDAllCertified=moment,OriginalDualPSDAllCertified=dual,NativeXCandidatePSDAllCertified=all(b['NativeXCandidatePSD'].get('PositiveSemidefiniteCertified') for b in reports),
  NegativeMomentBlocks=[b['BlockIndex'] for b in reports if b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],InconclusiveMomentBlocks=[b['BlockIndex'] for b in reports if not b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') and not b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],
  OriginalObjectiveValues={k:display(k,result[k]) for k in ['OriginalPrimalObjective','OriginalDualObjective','OriginalSignedObjectiveGap','OriginalMomentComplementarity','NativeComplementarity','OriginalPrimalLinearErrorTerm','OriginalDualLinearErrorTerm']},
  PhysicalR4Values=dict(PrimalR4=display('PrimalR4',Q.scale(result['OriginalPrimalObjective'],F(sign))),ApproximateDualR4=display('ApproximateDualR4',Q.scale(result['OriginalDualObjective'],F(sign)))),
  ExactOriginalScalarValues={k:Q.serial(result[k]) for k in ['OriginalPrimalObjective','OriginalDualObjective','OriginalSignedObjectiveGap']},ScalarEvaluationChecks=checks,
  OriginalGramResidualL1Upper=sum((arb(b['OriginalGramResidual']['UpperEnclosure']) for b in reports),arb(0)).str(100),
  AdmittedSDPPrimalWitnessCertified=moment,AdmittedSDPDualWitnessCertified=dual and stationary,CertifiedAdmittedSDPR4LowerBound=sign==1 and dual and stationary,CertifiedAdmittedSDPR4UpperBound=sign==-1 and dual and stationary,
  StrictDualRepairStillNeeded=not stationary,PhysicalBoundCertified=False,PhysicalGroundStateExistenceNotCertified=True,Scope='admitted finite-norm level10 SDP relaxation',RoundedTextCandidate=True,
  InputManifestSHA256=proof['NativeManifestSHA256'],GlobalPlanSHA256=proof['AuditPlanSHA256'],ExactObjectiveSHA256=proof['ExactObjectiveSHA256'],CoordinateChartSHA256=proof['CoordinateChartSHA256'],SourceBlockReports={str(bi):str(p) for bi,p in block_paths.items()})
 save(Path(pointroot)/'result.json',output);return output
