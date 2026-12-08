"""Check dual contractions in native cones through the common symbolic map."""
import argparse,importlib.util,json,os,time
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
r=Path(__file__).resolve().parent;spec=importlib.util.spec_from_file_location('rec',r/'reconstruct-parametric-original.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);read=m.read;save=m.save;digest=m.digest;ZERO=Decimal(0);TOL=Decimal('1e-7')
def scalar(c):return m.coefficient(tuple(tuple(t) for t in c))
def matrix(p,n):
 words=Path(p).read_text().split();assert list(map(int,words[:2]))==[n,n] and len(words)==2+n*n;values=[Decimal(x) for x in words[2:]];assert all(x.is_finite() for x in values);return [values[i*n:(i+1)*n] for i in range(n)]
def unscale_dual(small,power):return [[v/(Decimal(2)**int(power)) for v in row] for row in small]
def lift_dual(small,principal,dimension):
 assert len(small)==len(principal)==len(set(principal)) and all(1<=j<=dimension for j in principal);out=[[ZERO]*dimension for unused in range(dimension)]
 for i,a in enumerate(principal):
  for j,b in enumerate(principal):out[a-1][b-1]=small[i][j]
 return out
def accumulate(gradient,terms,weight):
 constant=ZERO
 for j,c in terms:
  value=weight*scalar(c)
  if j:gradient[j]=gradient.get(j,ZERO)+value
  else:constant+=value
 return constant
def pullback(gradient,mapping):
 result={j:v for j,v in gradient.items() if j not in mapping};constant=ZERO
 for j,row in mapping.items():
  if gradient.get(j):constant+=accumulate(result,row,gradient[j])
 return result,constant
def context(case,attempt,direction):
 model,work,seal,target=m.setup(case,attempt,direction);out=work/'original-audit';out.mkdir(exist_ok=True);return model,work,seal,target,out
def block(case,attempt,direction,number):
 model,work,seal,target,out=context(case,attempt,direction);path=model/('block-%02d.jsonl'%number);assert digest(path)==seal['ExactBlockFiles'][number-1]['SHA256'];header=read_header(path);n=header['Dimension'];solver_index=sum(read_header(model/('block-%02d.jsonl'%i))['Dimension']>0 for i in range(1,number));matrixpath=work/'out'/('Y_matrix_%d.txt'%solver_index);small=unscale_dual(matrix(matrixpath,n) if n else [],seal.get('ObjectiveScaleExactPowerTwo',0));asym=max((abs(small[i][j]-small[j][i]) for i in range(n) for j in range(n)),default=ZERO);assert asym<=TOL;gradient={};constant=ZERO
 if number<=30:
  full=lift_dual(small,header['OriginalPrincipalCoordinates'],header['OriginalDimension']);source=r/'next/parametric'/('source-%03d-cone.jsonl'%(191+number));proof=read(r/'next/parametric'/('source-%03d-result.json'%(191+number)));assert proof['Passed'] and digest(source)==proof['ConeJSONLSHA256'];x=Decimal(seal['X2ExactRational'][0])/Decimal(seal['X2ExactRational'][1])
  with source.open() as f:
   native=json.loads(next(f));assert native['Dimension']==len(full)
   for line in f:
    doc=json.loads(line);i,j=doc['I']-1,doc['J']-1;weight=full[i][j] if i==j else full[i][j]+full[j][i]
    if not weight:continue
    for power,part in doc['Powers']:
     assert power in [0,1,2] and all(len(monomial)==1 for monomial in part['Monomials']);constant+=accumulate(gradient,[(monomial[0],c) for monomial,c in zip(part['Monomials'],part['Coefficients'])]+[(0,part['Constant'])],weight*x**power)
  vector=read(work/'original-coordinate-values.json');scope='original-native-cone';sourcehash=proof['ConeJSONLSHA256']
 else:
  assert number==31 and seal['IsOuterRelaxation']
  with path.open() as f:
   next(f)
   for line in f:
    doc=json.loads(line);i,j=doc['I']-1,doc['J']-1;weight=small[i][j] if i==j else small[i][j]+small[j][i];constant+=accumulate(gradient,doc['Terms'],weight)
  vector=read(work/'free-original-coordinates.json');scope='explicit-outer-square-cone';sourcehash=digest(path)
 values={j:Decimal(v) for j,v in zip(vector['Indices'],vector['Values'])};complementarity=constant+sum((v*values[j] for j,v in gradient.items()),ZERO)
 save(out/('dual-block-%02d.json'%number),dict(Passed=True,Block=number,Scope=scope,Gradient=[[j,str(v)] for j,v in sorted(gradient.items()) if v],ConstantContraction=str(constant),Complementarity=str(complementarity),DualReducedMatrix=[[str(v) for v in row] for row in small],DualSymmetryResidual=str(asym),SourceSHA256=sourcehash,MatrixSHA256=digest(matrixpath) if n else None,OriginalCoordinateVectorSHA256=digest(work/'original-coordinate-values.json')))
def read_header(path):
 with Path(path).open() as f:return json.loads(next(f))
def prepare(case,attempt,direction):
 model,work,seal,target,out=context(case,attempt,direction);gradient={};constant=ZERO;complementarity=ZERO;hashes=[]
 for number in range(1,31):
  p=out/('dual-block-%02d.json'%number);doc=read(p);assert doc['Passed'] and doc['OriginalCoordinateVectorSHA256']==digest(work/'original-coordinate-values.json');constant+=Decimal(doc['ConstantContraction']);complementarity+=Decimal(doc['Complementarity'])
  for j,v in doc['Gradient']:gradient[j]=gradient.get(j,ZERO)-Decimal(v)
  hashes.append(digest(p))
 objective=read(r/'next/parametric-lift/objective.json');assert objective=={'Indices':[7],'Coefficients':[[[1,'-1','2']]],'Constant':[]};sign=1 if direction=='lower' else -1;gradient[7]=gradient.get(7,ZERO)-Decimal(sign)/2
 save(out/'original-gradient.json',dict(Passed=True,Gradient=[[j,str(v)] for j,v in sorted(gradient.items()) if v],ObjectiveConstant='0',ConstantContraction=str(constant),Complementarity=str(complementarity),DualBlockSHA256=hashes))
def contract(case,attempt,direction,rank):
 model,work,seal,target,out=context(case,attempt,direction);doc=read(out/'original-gradient.json');gradient={j:Decimal(v) for j,v in doc['Gradient']};task=read(target/'plan.json')['Tasks'][rank];assert digest(task['Path'])==task['SHA256'];result={};constant=ZERO
 with Path(task['Path']).open() as f:
  for line in f:
   row=json.loads(line);weight=gradient.get(row['OriginalCoordinate'],ZERO)
   if weight:constant+=accumulate(result,row['Terms'],weight)
 save(out/('dual-contract-%03d.json'%rank),dict(Passed=True,Rank=rank,Gradient=[[j,str(v)] for j,v in result.items() if v],Constant=str(constant),InputSHA256=digest(out/'original-gradient.json'),NativeMapPartSHA256=task['SHA256']))
def weighted_stationarity(gradient,values):
 assert set(gradient)<=set(values),'Unmapped stationarity coordinate'
 return sum((abs(v*values[j]) for j,v in gradient.items()),ZERO)

def verify_psd_precision_reports(folder,count):
 reports=[]
 for digits,directory in [(600,folder),(800,folder/'dual-precision-crosscheck')]:
  for number in range(1,count+1):
   p=read(directory/('dual-PSD-%02d.json'%number));assert p['Block']==number and p.get('WorkingPrecisionDigits',600)==digits and p['OriginalDualBlockSHA256']==digest(folder/('dual-block-%02d.json'%number))
   assert Decimal(p['AbsoluteThreshold'])==TOL
   reports.append(p)
 return all(p['Passed'] for p in reports)

def ensure_dual_precision_crosscheck(case,attempt,direction,count,folder,dependency=None):
 paths=[folder/'dual-precision-crosscheck'/('dual-PSD-%02d.json'%i) for i in range(1,count+1)]
 if all(path.exists() for path in paths):return None
 spec=importlib.util.spec_from_file_location('precision_submit',r/'parametric-elimination.py');e=importlib.util.module_from_spec(spec);spec.loader.exec_module(e)
 tag=case+'-'+attempt+'-'+direction+'-dual-psd800'
 env='export BFSS_AUDIT_CASE='+case+' BFSS_AUDIT_ATTEMPT='+attempt+' BFSS_SOLVE_DIRECTION='+direction+' BFSS_AUDIT_PRECISION=800\n'
 job=e.submit(tag,env+'/apps/soft/mathemetica/Wolfram/Mathematica/13.3/Executables/math -script '+str(r/'audit-plus-dual-psd.wls'),dependency=dependency,array='0-'+str(count-1)+'%8',cpus=1)
 save(folder/'dual-800-submission.json',dict(Job=job,WorkingPrecisionDigits=800,Blocks=count,RequiredForAcceptance=True,SameAbsoluteThreshold=str(TOL)))
 return job

def publish_audit(work,result,candidate):
 if candidate.get('DiagnosticOnly'):
  assert candidate['NotForBoundAcceptance'] and work.parent.name.startswith('diagnostic-review-')
  result.update(DiagnosticOnly=True,DiagnosticChecksPassed=result['Passed'],NumericalDualChecksPassed=result['DualBoundNumericallyValidated'],AuditedDualObjectiveCandidate=result.pop('ValidatedBoundCandidate'),DualBoundNumericallyValidated=False,GlobalBoundNumericallyValidated=False,FullOriginalModelOptimalityValidated=False,BoundCertified=False,SourceStatePhysicalGuardPassed=candidate.get('PhysicalStateAuditPassed',False))
  save(work/'diagnostic-dual-result.json',result)
 else:save(work/'validated-result.json',result)

def finalize(case,attempt,direction):
 model,work,seal,target,out=context(case,attempt,direction);count=len(seal['ExactBlockFiles']);ensure_dual_precision_crosscheck(case,attempt,direction,count,out)
 for unused in range(576):
  if all((out/'dual-precision-crosscheck'/('dual-PSD-%02d.json'%i)).exists() for i in range(1,count+1)):break
  time.sleep(25)
 else:raise RuntimeError('Required800-digit dual PSD reports are incomplete after4hours; no bound accepted')
 psd_precision_passed=verify_psd_precision_reports(out,count)
 doc=read(out/'original-gradient.json');original={j:Decimal(v) for j,v in doc['Gradient']};commonfree=set(read(r/'next/parametric-model/manifest.json')['OriginalFreeCoordinateIndices']);gradient={j:v for j,v in original.items() if j in commonfree};constant=ZERO;sha=digest(out/'original-gradient.json');tasks=read(target/'plan.json')['Tasks']
 for rank,task in enumerate(tasks):
  part=read(out/('dual-contract-%03d.json'%rank));assert part['Passed'] and part['Rank']==rank and part['InputSHA256']==sha and part['NativeMapPartSHA256']==task['SHA256'];constant+=Decimal(part['Constant'])
  for j,v in part['Gradient']:gradient[j]=gradient.get(j,ZERO)+Decimal(v)
 x=Decimal(seal['X2ExactRational'][0])/Decimal(seal['X2ExactRational'][1])
 for j,v in {1:x,3:Decimal('0.5'),5:Decimal('-0.5'),9:Decimal('0.5')}.items():constant+=original.get(j,ZERO)*v
 point=r/'next/sdp-cases'/case.removesuffix('-folded');pointseal=read(point/'setup.json');assert digest(point/'evaluated-parameter-map.jsonl')==pointseal['EvaluatedParameterMapSHA256'];mapping={}
 with (point/'evaluated-parameter-map.jsonl').open() as f:
  for line in f:row=json.loads(line);mapping[row['OriginalCoordinate']]=row['Terms']
 gradient,c=pullback(gradient,mapping);constant+=c;complementarity=Decimal(doc['Complementarity']);nativeconstant=Decimal(doc['ConstantContraction']);count=len(seal['ExactBlockFiles'])
 if count==31:
  extra=read(out/'dual-block-31.json');assert extra['Passed'] and extra['Scope']=='explicit-outer-square-cone'
  for j,v in extra['Gradient']:gradient[j]=gradient.get(j,ZERO)-Decimal(v)
  nativeconstant+=Decimal(extra['ConstantContraction']);complementarity+=Decimal(extra['Complementarity'])
 freevector=read(work/'free-original-coordinates.json');freevalues={j:Decimal(v) for j,v in zip(freevector['Indices'],freevector['Values'])};weighted=weighted_stationarity(gradient,freevalues);absolutecomp=sum((abs(Decimal(read(out/('dual-block-%02d.json'%i))['Complementarity'])) for i in range(1,count+1)),ZERO);stationarity=max((abs(v) for v in gradient.values()),default=ZERO);dual=Decimal(doc['ObjectiveConstant'])-nativeconstant+constant;originalvector=read(work/'original-coordinate-values.json');assert originalvector['Indices']==list(range(1,146309));k=-Decimal(originalvector['Values'][6])/2;sign=1 if direction=='lower' else -1;gap=sign*k-dual;candidate=m.audit_input(work);difference=abs(dual-sign*Decimal(candidate['BoundCandidate']));dualpassed=psd_precision_passed and stationarity<=TOL and abs(gap)<=TOL and abs(complementarity)<=TOL and difference<=TOL and weighted<=TOL and absolutecomp<=TOL;primal=read(work/'original-primal-result.json');assert primal['OriginalCoordinateValuesSHA256']==digest(work/'original-coordinate-values.json')
 publish_audit(work,dict(Passed=dualpassed and primal['Passed'],DualBoundNumericallyValidated=dualpassed,GlobalBoundNumericallyValidated=dualpassed,OriginalPrimalFeasible=primal['Passed'],FullOriginalModelOptimalityValidated=dualpassed and primal['Passed'],ValidatedBoundCandidate=str(sign*dual),OriginalPrimalObjectiveK=str(k),StationarityFreeResidual=str(stationarity),AbsoluteWeightedStationarity=str(weighted),AbsoluteBlockComplementaritySum=str(absolutecomp),DualityGap=str(gap),Complementarity=str(complementarity),SolverBoundDifference=str(difference),AbsoluteThreshold=str(TOL),DualPSDBlocksChecked=count,Additional800DigitDualChecks=count,DualPSDPrecisionDigits=[600,800],AllDualPSDBlocksPassed600And800Digits=psd_precision_passed,IsOuterRelaxationSolverInput=seal['IsOuterRelaxation'],ExactRationalSOSCertificate=False,EqualityMultipliersExplicitlyEvaluated=False,EqualityDualLift='certified common exact map followed by its rational specialization; native cones lifted to original principal coordinates',OriginalProductIdentitiesCheckedByPrimalAudit=True),candidate)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['block','prepare','contract','finalize']);p.add_argument('--case',required=True);p.add_argument('--attempt',default='common-map');p.add_argument('--direction',choices=['lower','upper'],required=True);args=p.parse_args();base=(args.case,args.attempt,args.direction)
 if args.mode in ['block','contract']:globals()[args.mode](*base,int(os.environ['SLURM_ARRAY_TASK_ID'])+(1 if args.mode=='block' else 0))
 else:globals()[args.mode](*base)
