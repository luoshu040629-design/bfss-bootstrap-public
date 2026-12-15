"""Prepare a reversible 488-variable chart from the certified support, without solving."""
import base64,gzip,hashlib,io,json,os,sys,time,traceback,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
import full_raw_dual_repair_worker_v1 as OLD
from high_ward_gram_entry_chart_v1 import build,forward,backward,inverse_transpose,dyadic_upper_power
from high_ward_dual_repair_math_v1 import add,mul,scale
from flint import fmpq as F,fmpq_mat as M,arb,ctx
Q=OLD.Q;S=None
read=OLD.read;sha=OLD.sha;save=OLD.save

def progress(stage,**values):
 item=dict(Type='gram-chart-progress',Stage=stage,**values);save(S/'progress.json',item);print(json.dumps(item,separators=(',',':')),flush=True)

def dot(left,right):
 result=Q.ZERO
 for a,b in zip(left,right):result=add(result,mul(a,b))
 return result

def vector(root,point,plan):
 snapshot=read(Path(root)/'live-states'/point/'archive-manifest.json');ref=snapshot['VectorSources'][0]
 with zipfile.ZipFile(ref['Archive']) as archive:raw=archive.read(ref['Member'])
 assert hashlib.sha256(raw).hexdigest()==ref['SHA256'];tokens=raw.split();assert tokens[:2]==[b'488',b'1'] and len(tokens)==490
 powers=plan['Points'][point]['VariablePowersTwo']
 return [(F(token.decode())*F(2)**powers[k+1],F(0)) for k,token in enumerate(tokens[2:])]

def display(value):return (arb(value[0])+arb(2).sqrt()*arb(value[1])).str(60)

def main():
 global S
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 cfg=read(os.environ['WARD_GRAM_CHART_TASK']);S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(exist_ok=True)
 assert S.parent==Path('/tmp') and S.name.startswith('su3-high-Ward-project-');ctx.prec=1536;ctx.threads=int(os.environ.get('SLURM_CPUS_PER_TASK','1'))
 assert sha(cfg['NativeManifest'])==cfg['NativeManifestSHA256'] and sha(cfg['GlobalPlan'])==cfg['GlobalPlanSHA256']
 plan=read(cfg['GlobalPlan']);OLD.CFG=cfg;OLD.PLAN=plan;OLD.S=S
 supportpath=Path(cfg['SupportArchive'])/'support-rows.json.gz';assert sha(supportpath)==cfg['SupportSHA256']
 cert=read(Path(cfg['SupportArchive'])/'support-certificate.json');assert cert['ExactFullColumnRankCertified'] and cert['Rank']==488 and cert['InputManifestSHA256']==cfg['NativeManifestSHA256']
 with gzip.open(supportpath,'rt') as stream:support=json.load(stream)
 assert len(support)==488
 progress('building-exact-invertible-Gram-entry-chart',Order=488,SupportReused=True)
 start=time.monotonic();chart=build(support,F,M);elapsed=time.monotonic()-start
 progress('exact-chart-inverse-replayed',Order=488,Seconds=elapsed)
 points=['0.375','1.5'];vectors={p:vector(cfg['AuditRoot'],p,plan) for p in points};anchor=vectors['0.375']
 anchor_audit=read(Path(cfg['AuditRoot'])/'0.375/result.json');assert anchor_audit['Generation']==21 and anchor_audit['AdmittedSDPPrimalWitnessCertified']
 assert len(anchor_audit['SourceBlockReports'])==348 and all(read(path)['OriginalMomentGramPSD'].get('StrictPositiveDefinite') for path in anchor_audit['SourceBlockReports'].values())
 raw_anchor=forward(chart,anchor,F,M);constants=[scale(Q.parse(dict(item['Coefficients']).get(0,['0','0'])),1 if item['I']==item['J'] else 2) for item in support]
 anchor_entries=[add(a,b) for a,b in zip(raw_anchor,constants)];powers=[dyadic_upper_power(q,F) for q in anchor_entries]
 records={}
 for point in points:
  q=vectors[point];centered=[add(a,Q.neg(b)) for a,b in zip(q,anchor)];raw=forward(chart,centered,F,M);z=[scale(v,F(2)**-p) for v,p in zip(raw,powers)]
  rebuilt=[add(v,a) for v,a in zip(backward(chart,[scale(v,F(2)**p) for v,p in zip(z,powers)],F,M),anchor)]
  assert rebuilt==q,'Exact original checkpoint roundtrip'
  old,rho,d,t=OLD.point_data(point);rho_new=[scale(v,F(2)**p) for v,p in zip(inverse_transpose(chart,rho,F,M),powers)]
  error=dot(rho,q);offset=dot(rho,anchor);remaining=dot(rho_new,z)
  assert error==add(offset,remaining),'The stationarity-error pairing was not invariant'
  d_new=add(d,offset);p=Q.parse(old['ExactOriginalScalarValues']['OriginalPrimalObjective'])
  transformed_gap=add(p,Q.neg(d_new));old_gap=Q.parse(old['ExactOriginalScalarValues']['OriginalSignedObjectiveGap'])
  assert transformed_gap==add(old_gap,Q.neg(offset))
  objective=read(Path(cfg['ScaledRoot'])/('objective-'+point.replace('.','p')+'.json'));vp=plan['Points'][point]['VariablePowersTwo'];c=[Q.ZERO]*488;c0=Q.ZERO
  for k,raw_c in objective['Coefficients']:
   if k:c[k-1]=scale(Q.parse(raw_c),F(2)**-vp[k])
   else:c0=Q.parse(raw_c)
  new_c=[scale(v,F(2)**power) for v,power in zip(inverse_transpose(chart,c,F,M),powers)]
  new_c0=add(c0,dot(c,anchor));assert p==add(new_c0,dot(new_c,z)),'Exact objective transform'
  records[point]=dict(Generation=21,ExactCoordinateRoundtrip=True,ExactObjectiveTransform=True,ExactStationarityPairingIdentity=True,
   OriginalPrimalObjective=display(p),OriginalApproximateDualObjective=display(d),CenteredApproximateDualObjective=display(d_new),
   CenteredSignedObjectiveGap=display(transformed_gap),DualResidualTimesAnchor=display(offset),DualResidualTimesCenteredCoordinates=display(remaining),
   ObjectiveConstant=Q.serial(new_c0),ObjectiveCoefficients=[[k+1,Q.serial(v)] for k,v in enumerate(new_c) if v!=Q.ZERO],
   ApproximateDualObjectiveShiftIsNotAnExactStationarityRepair=True,PhysicalBoundCertified=False)
  with gzip.open(S/('chart-checkpoint-'+point.replace('.','p')+'.json.gz'),'wt') as stream:
   json.dump(dict(OriginalQ=[Q.serial(v) for v in q],CenteredZ=[Q.serial(v) for v in z],TransformedStationarityResidual=[Q.serial(v) for v in rho_new]),stream,separators=(',',':'))
  progress('original-checkpoint-chart-and-objective-replayed',Point=point,Order=488)
 artifact=dict(Version=1,Variables=488,PhysicalConesPreserved=348,NoConstraintsDeleted=True,NoFacialReduction=True,
  Formula='q=q_anchor+B_inverse*diag(2^powers)*z; B_ij=(1 if diagonal else 2)*original_Gram_entry_derivative',
  InverseFormula='B_inverse=diag(sqrt2^column_powers)*R_inverse*diag(sqrt2^-row_powers)',
  RowRadicalPowers=chart['RowRadicalPowers'],ColumnRadicalPowers=chart['ColumnRadicalPowers'],EntryPowersTwo=powers,
  RationalMatrix=[[str(chart['RationalMatrix'][i,j]) for j in range(488)] for i in range(488)],
  RationalInverse=[[str(chart['RationalInverse'][i,j]) for j in range(488)] for i in range(488)],
  AnchorOriginalQ=[Q.serial(v) for v in anchor],SupportSHA256=cfg['SupportSHA256'],InputManifestSHA256=cfg['NativeManifestSHA256'],GlobalPlanSHA256=cfg['GlobalPlanSHA256'])
 with gzip.open(S/'exact-Gram-entry-chart.json.gz','wt') as stream:json.dump(artifact,stream,separators=(',',':'))
 result=dict(Passed=True,Stage='equivalent-coordinate-chart-prepared',Variables=488,PhysicalConesPreserved=348,SupportReused=True,
  ExactRationalInverseBothProductsReplayed=True,InverseSeconds=elapsed,AnchorPoint='0.375',AnchorGeneration=21,
  AnchorOriginalGramStrictlyPositive=True,EntryScalePowerRange=[min(powers),max(powers)],CheckpointChecks=records,
  ChartArtifact='exact-Gram-entry-chart.json.gz',ChartSHA256=sha(S/'exact-Gram-entry-chart.json.gz'),
  Full348PencilTransformationCompleted=False,NewNativeSolveStarted=False,ConditionImprovementCertified=False,
  ExactDualStationarityRepair=False,NativeSolversUnchanged=True,PhysicalBoundCertified=False)
 save(S/'result.json',result)

if __name__=='__main__':
 passed=False
 try:main();passed=True
 except BaseException:
  if S is None:S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(exist_ok=True)
  save(S/'error.json',dict(Error=traceback.format_exc(),NativeSolversUnchanged=True))
 buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(S.iterdir()):
   if path.name!='progress.json' and (path.name.endswith('.json') or path.name.endswith('.json.gz')):archive.write(path,path.name)
 raw=buffer.getvalue()
 for at in range(0,len(raw),24576):
  part=raw[at:at+24576];print(json.dumps(dict(Type='archive-chunk',Offset=at,Data=base64.b64encode(part).decode(),SHA256=hashlib.sha256(part).hexdigest()),separators=(',',':')),flush=True)
 print(json.dumps(dict(Type='complete',Passed=passed,ArchiveBytes=len(raw),ArchiveSHA256=hashlib.sha256(raw).hexdigest()),separators=(',',':')),flush=True)
 if not passed:sys.exit(1)
