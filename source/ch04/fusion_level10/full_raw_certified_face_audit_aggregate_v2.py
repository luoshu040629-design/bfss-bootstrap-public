"""Certify the original signed objective, rectangular lift, and exact residual."""
import gzip,json,sys
from pathlib import Path
def aggregate(model,pointroot,paths,snapshot):
 from flint import fmpq as F,fmpq_mat as M,arb,ctx
 import full_raw_radius_original_audit_worker_v1 as W
 from high_ward_active_pencil import NativeQuadratic
 from high_ward_gram_entry_chart_v1 import inverse_transpose
 from full_raw_rechart_audit_math_v1 import load_chart
 from full_raw_certified_face_audit_math_v2 import add,mul,scale,neg,restore_raw_q
 Q=NativeQuadratic(F);point=model['Point'];sign=model['PhysicalObjectiveSign'];seed=json.loads(gzip.decompress(Path(model['SeedState']).read_bytes()));chart=load_chart(model['CoordinateChart'],F,M);W.CFG=dict(NativeManifestSHA256=model['NativeManifestSHA256']);tokens=W.member(snapshot['VectorSources'][0]).split();assert len(tokens)==488;native=[W.rational(v.decode()) for v in tokens[2:]];raw=restore_raw_q(chart,native,seed['RemovedNullCoordinates'],F,M);zero=(F(0),F(0));rawterms={}
 symbolic=json.loads(Path(model['OriginalRawR4Symbolic']).read_text())
 for k,pair in symbolic['Coefficients']:
  q=scale(tuple(F(v) for v in pair),F(sign))
  if k==489:k=0;q=scale(q,F(model['FixedR2']))
  rawterms[k]=add(rawterms.get(k,zero),q)
 primal=rawterms.get(0,zero)
 for k,q in enumerate(raw,1):primal=add(primal,mul(rawterms.get(k,zero),q))
 dual=rawterms.get(0,zero);comp=nc=error=padding=zero;derivatives=[zero]*488;reports=[]
 assert set(paths)==set(range(348))
 for bi,path in sorted(paths.items()):
  b=json.loads(Path(path).read_text());assert b['Passed'] and b['BlockIndex']==bi and b['NativeManifestSHA256']==model['NativeManifestSHA256'] and b['ExactRectangularLiftPairingPassed'];reports.append(b);v={k:Q.parse(q) for k,q in b['ExactScalarContributions'].items()};dual=add(dual,v['NegativeOriginalConstantPairing']);comp=add(comp,v['OriginalMomentComplementarity']);nc=add(nc,v['NativeComplementarity']);error=add(error,v['ProjectedPrimalLinearErrorTerm']);padding=add(padding,v['ComputationalIdentityPaddingPairing'])
  for k,q in b['OriginalDerivativeContractions']:derivatives[k-1]=add(derivatives[k-1],Q.parse(q))
 rho=[add(rawterms.get(k+1,zero),neg(v)) for k,v in enumerate(derivatives)];weighted=zero
 for r,q in zip(rho,raw):weighted=add(weighted,mul(r,q))
 gap=add(primal,neg(dual));assert gap==add(comp,weighted);assert gap==add(add(add(nc,error),neg(padding)),weighted)
 nr=[scale(q,F(2)**p) for q,p in zip(inverse_transpose(chart,rho,F,M),chart['EntryPowersTwo'])];assert nr[485]==zero and nr[487]==zero,'Lifted dual retained a component along a certified exposing direction';mapping=list(range(1,486))+[487];reduced=[nr[k-1] for k in mapping];nweighted=zero
 for q,v in zip(reduced,native):nweighted=add(nweighted,scale(q,v))
 anchor=sumq=zero
 for q,a in zip(rho,chart['AnchorOriginalQ']):anchor=add(anchor,mul(q,tuple(F(v) for v in a)))
 nativegap=add(add(gap,neg(anchor)),padding);assert nativegap==add(add(nc,error),nweighted)
 objective=json.loads(Path(model['ExactObjectivePath']).read_text());terms=dict(objective['Coefficients']);np=tuple(F(v) for v in terms.get(0,['0','0']));old=[zero]*488
 for k,value in zip(mapping,native):old[k-1]=(value,F(0))
 for k,pair in terms.items():
  if k:np=add(np,mul(tuple(F(v) for v in pair),old[k-1]))
 assert np==primal,'Signed physical objective changed in the quotient model'
 exact=dict(OriginalResidual=[Q.serial(q) for q in rho],Native486Residual=[Q.serial(q) for q in reduced],OriginalPrimalObjective=Q.serial(primal),OriginalDualObjective=Q.serial(dual),InputManifestSHA256=model['NativeManifestSHA256'],OriginalNullCovectorComponentExactlyZero=True)
 (Path(pointroot)/'stationarity-exact.json.gz').write_bytes(gzip.compress(json.dumps(exact,separators=(',',':')).encode(),compresslevel=3))
 def display(q):
  oldbits=ctx.prec
  try:
   for bits in [1536,3072,6144,12288,24576,32768]:
    ctx.prec=bits;v=arb(q[0])+arb(2).sqrt()*arb(q[1]);mid=arb(v.str(100,radius=False))
    if (v-mid).abs_upper()<(arb(1)+v.abs_upper())*arb(2)**-300:return v.str(100)
   return v.str(100)
  finally:ctx.prec=oldbits
 moment=all(b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') for b in reports);zd=all(b['OriginalDualPSDByExactRectangularCongruence'].get('PositiveSemidefiniteCertified') for b in reports);stationary=all(q==zero for q in rho)
 result=dict(Passed=True,OriginalCoordinateAuditCompleted=True,Point=point,Observable='R4',Variables=486,OriginalVariables=488,PhysicalConesAudited=348,ExactPhysicalR4ObjectiveReplayed=True,ExactOriginalGapIdentityPassed=True,ExactNativeGapIdentityPassed=True,All348ExactRectangularLiftIdentitiesPassed=True,OriginalMomentGramPSDAllCertified=moment,OriginalDualPSDAllCertified=zd,NativeXCandidatePSDAllCertified=all(b['NativeXCandidatePSD'].get('PositiveSemidefiniteCertified') for b in reports),NativeYCandidatePSDAllCertified=all(b['NativeYCandidatePSD'].get('PositiveSemidefiniteCertified') for b in reports),ExactOriginalDualStationarity=stationary,OriginalDualStationarityResidual=W.norm_report(rho),Native486DualStationarityResidual=W.norm_report(reduced),OriginalNullCovectorComponentExactlyZero=True,OriginalObjectiveValues={k:display(q) for k,q in dict(Primal=primal,Dual=dual,Gap=gap,OriginalMomentComplementarity=comp,NativeComplementarity=nc,ProjectedPrimalLinearErrorTerm=error,IdentityPadding=padding,OriginalDualLinearErrorTerm=weighted,NativeDualLinearErrorTerm=nweighted).items()},PhysicalPrimalR4=display(scale(primal,F(sign))),ApproximateDualR4=display(scale(dual,F(sign))),NegativeMomentBlocks=[b['BlockIndex'] for b in reports if b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],InconclusiveMomentBlocks=[b['BlockIndex'] for b in reports if not b['OriginalMomentGramPSD'].get('PositiveSemidefiniteCertified') and not b['OriginalMomentGramPSD'].get('NegativeDirectionCertified')],AdmittedSDPPrimalWitnessCertified=moment,CertifiedAdmittedSDPR4LowerBound=sign==1 and zd and stationary,CertifiedAdmittedSDPR4UpperBound=sign==-1 and zd and stationary,StrictDualRepairStillNeeded=not stationary,NativePositiveXNotUsedAsOriginalGramPSDProof=True,NoOriginalGramConstraintDeleted=True,InputManifestSHA256=model['NativeManifestSHA256'],PhysicalBoundCertified=False,Scope='admitted finite-norm level10 SDP relaxation')
 W.save(Path(pointroot)/'result.json',result);return result
