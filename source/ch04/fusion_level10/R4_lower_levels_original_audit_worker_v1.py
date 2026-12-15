"""Independent original-Gram and dual-adjoint audit of a saved low-level candidate."""
import concurrent.futures,gzip,hashlib,json,multiprocessing,os,re,sys,time,traceback
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace
from flint import fmpq as F,arb,ctx
from full_raw_original_audit_math import interval_psd
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));ROOT=H/'complete-low-levels-679-v1';START=time.monotonic();Z=(F(0),F(0));ONE=(F(1),F(0));CURRENT=None
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def scale(a,b):return a[0]*b,a[1]*b
def parse(q):return F(q[0]),F(q[1])
def ser(q):return [str(q[0]),str(q[1])]
def bound(q):return abs(q[0])+2*abs(q[1])
def numeric(q):return (arb(q[0])+arb(2).sqrt()*arb(q[1])).str(45,radius=False)
def acc(row,j,q):
 v=add(row.get(j,Z),q)
 if v==Z:row.pop(j,None)
 else:row[j]=v
def pair(g,z):
 ans=Z
 for i in range(len(g)):
  for j in range(i+1):ans=add(ans,scale(g[i][j],z[i][j]*(1 if i==j else 2)))
 return ans
def emit(kind,**data):print(json.dumps(dict(Type=kind,Seconds=time.monotonic()-START,**data),separators=(',',':')),flush=True)
def memory():return int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))*1024
Q=SimpleNamespace(ZERO=Z,F=F,add=add,neg=neg,mul=mul,scale=scale,parse=parse)
def psd(g):return interval_psd(g,Q,initial_bits=1536,max_bits=32768)
def matrix(path,n,memberhash):
 assert sha(path)==memberhash;tokens=path.read_text().split();assert len(tokens)==n*n+2 and list(map(int,tokens[:2]))==[n,n];a=[[F(str(Fraction(v))) for v in tokens[2+i*n:2+(i+1)*n]] for i in range(n)];correction=F(0)
 for i in range(n):
  for j in range(i):
   correction=max(correction,abs(a[i][j]-a[j][i])/2);a[i][j]=a[j][i]=(a[i][j]+a[j][i])/2
 return a,correction
def evaluate(entries,values):
 out=Z
 for k,q in entries:out=add(out,mul(parse(q),values[int(k)]))
 return out
def block(task):
 rawrec,projrec,scaling=task;c=CURRENT;bi=rawrec['OriginalBlockIndex'];rawpath=c['RawRoot']/rawrec['Path'];projpath=c['ProjectionRoot']/projrec['Path'];assert sha(rawpath)==rawrec['SHA256'] and sha(projpath)==projrec['SHA256'];ctx.prec=1536;ctx.threads=1
 with gzip.open(rawpath,'rt') as f:raw=json.load(f)
 with gzip.open(projpath,'rt') as f:projection=json.load(f)
 assert projection['RawGramSHA256']==rawrec['SHA256'] and projection['ChartSHA256']==c['ChartSHA256'];n=raw['Order'];realonly=projection['ExactlyReal'];nr=n if realonly else 2*n;g=[[Z]*nr for _ in range(nr)]
 for form in raw['Forms']:
  _,blockid,i,j,part=form['Label'];assert blockid==bi and 0<=i<=j<n;value=evaluate(form['Entries'],c['RawValues'])
  if part==0:
   g[i][j]=g[j][i]=value
   if not realonly:g[i+n][j+n]=g[j+n][i+n]=value
  else:
   assert i<j
   if realonly:assert value==Z,'Projected-real block has a nonzero original imaginary entry'
   else:g[i][j+n]=g[j+n][i]=neg(value);g[j][i+n]=g[i+n][j]=value
 for kernel in projection['ExactCommonKernel']:
  v={int(k):parse(q) for k,q in kernel}
  for i in range(nr):
   value=Z
   for j,q in v.items():value=add(value,mul(g[i][j],q))
   assert value==Z,'Original moment matrix does not annihilate the certified common kernel'
 indices=projection['PrincipalRealIndices'];gr=[[g[i][j] for j in indices] for i in indices];ng=len(indices);projected={}
 for form in projection['Forms']:
  _,bid,i,j=form['Label'];assert bid==bi;projected[i,j]=evaluate(form['Entries'],c['FreeValues'])
 assert all(gr[i][j]==projected.get((i,j),Z) for i in range(ng) for j in range(i,ng)),'Original and exported projected Gram differ'
 if not ng:
  assert not any(v!=Z for row in g for v in row);return dict(OriginalBlockIndex=bi,OriginalGramPSD=dict(PositiveSemidefiniteCertified=True,NegativeDirectionCertified=False,Method='exact-zero-original-block'),NativeXPSD=dict(PositiveSemidefiniteCertified=True),NativeYPSD=dict(PositiveSemidefiniteCertified=True),RawAdjoint={},Complementarity=ser(Z),ExactCommonKernelReplayPassed=True,ExactOriginalProjectionReplayPassed=True,NoNativeCone=True)
 assert scaling['SourceExactSHA256']==projrec['SHA256'];assert scaling['Order']==ng;nb=scaling['NativeBlock']-1;rows=scaling['Rows'];xp=c['State']/('out/X_matrix_%d.txt'%nb);yp=c['State']/('out/Y_matrix_%d.txt'%nb);x,xskew=matrix(xp,ng,c['MemberHashes'][str(xp.relative_to(c['State']))]);y,yskew=matrix(yp,ng,c['MemberHashes'][str(yp.relative_to(c['State']))]);zsmall=[[y[i][j]*F(2)**(rows[i]+rows[j]) for j in range(ng)] for i in range(ng)];z=[[F(0)]*nr for _ in range(nr)]
 for i,ii in enumerate(indices):
  for j,jj in enumerate(indices):z[ii][jj]=zsmall[i][j]
 grad={}
 for form in raw['Forms']:
  _,bid,i,j,part=form['Label']
  if part==0:weight=(z[i][j] if realonly else z[i][j]+z[i+n][j+n])*(1 if i==j else 2)
  else:weight=F(0) if realonly else 2*(-z[i][j+n]+z[j][i+n])
  for k,q in form['Entries']:acc(grad,int(k),scale(parse(q),weight))
 comp=pair(gr,zsmall);rawpair=Z
 for j,q in grad.items():rawpair=add(rawpair,mul(q,c['RawValues'][j]))
 assert comp==rawpair,'Original adjoint and original Gram pairing disagree';residual=F(0)
 for i in range(ng):
  for j in range(ng):residual=max(residual,bound(add(gr[i][j],(-x[i][j]*F(2)**(-rows[i]-rows[j]),F(0)))))
 return dict(OriginalBlockIndex=bi,NativeBlock=nb,OriginalComplexOrder=n,ExactlyReal=realonly,OriginalRealOrder=nr,ReducedOrder=ng,CommonKernelDimension=projection['CommonKernelDimension'],RawGramSHA256=rawrec['SHA256'],ProjectionSHA256=projrec['SHA256'],NativeXSHA256=sha(xp),NativeYSHA256=sha(yp),OriginalGramPSD=psd(gr),NativeXPSD=psd([[(v,F(0)) for v in row] for row in x]),NativeYPSD=psd([[(v,F(0)) for v in row] for row in y]),ExactCommonKernelReplayPassed=True,ExactOriginalProjectionReplayPassed=True,ExactAdjointPairingPassed=True,OriginalDualPSDHasExactCongruenceWitness=True,NativeXSymmetryCorrection=str(xskew),NativeYSymmetryCorrection=str(yskew),OriginalGramMinusNativeXUpperBound=str(residual),RawAdjoint={str(k):ser(v) for k,v in grad.items()},Complementarity=ser(comp))
def selftest():
 assert psd([[ONE,Z],[Z,ONE]])['PositiveSemidefiniteCertified'];assert psd([[Z,ONE],[ONE,ONE]])['NegativeDirectionCertified'];a=(F(3,2),F(1,7));b=(F(2,3),F(-1,5));assert mul(a,b)==mul(b,a)
 # An imaginary Hermitian entry contributes to four real off-diagonal entries.
 z=[[F((i+1)*(j+1)) for j in range(4)] for i in range(4)];g=[[Z]*4 for _ in range(4)];v=(F(2,7),F(1,3));g[0][3]=g[3][0]=neg(v);g[1][2]=g[2][1]=v;assert pair(g,z)==scale(v,2*(-z[0][3]+z[1][2]));return True
def audit_case(spec):
 global CURRENT
 key=spec['Key'];level=spec['Level'];kind=spec['Kind'];globalcase=kind in ['xmin','xmax'];sign=-1 if kind in ['Kupper','xmax','R4upper'] else 1;terminal=H/'R4-lower-levels-auto-20261215-v1/native-solve-v1/terminal'/key;result=read(terminal/'result.json');state=terminal/'state';assert result['Passed'] and result['AllMembersSHA256Verified'];nativepath=Path(spec['NativeManifest']);assert sha(nativepath)==spec['NativeManifestSHA256']==result['NativeManifestSHA256'];native=read(nativepath);m=native['Levels'][str(level)];plan=m['CoordinatePlan'];assert plan['InvisibleVariablesHaveAnExactFeasibleRepresentativeWithFreeComponentsZero'] and plan['AllInvisibleDirectionsExactlyKAndR2Orthogonal'];hashes={v['Path']:v['SHA256'] for v in read(state/'archive-members.json')['Files']};xp=state/'out/x.txt';assert sha(xp)==hashes['out/x.txt'];tokens=xp.read_text().split();coords=plan['GlobalNativeRawCoordinates'] if globalcase else plan['FixedNativeRawCoordinates'];assert list(map(int,tokens[:2]))==[len(coords),1] and len(tokens)==len(coords)+2;powers={int(j):v for j,v in plan['VariablePowersTwo'].items()}
 er=read(ROOT/'exact-elimination-v1/result.json');gr=read(ROOT/'raw-gram-extraction-v2/result.json');pr=read(ROOT/'affine-gram-projection-v1/result.json')
 for receipt in [er,gr,pr]:assert receipt['Passed'] and receipt['AllMembersSHA256Verified'] and sha(receipt['Extraction'])==receipt['ExtractionSHA256']
 exact=read(er['Extraction']);rawindex=read(gr['Extraction']);projindex=read(pr['Extraction']);info=exact['Levels'][str(level)];chartpath=ROOT/'exact-elimination-v1/complete'/info['ChartPath'];assert sha(chartpath)==info['ChartSHA256']
 with gzip.open(chartpath,'rt') as f:chart=json.load(f)
 assert chart['AllSelectedOriginalRowsReplayedExactly'] and chart['NoHigherLevelEqualityEliminationUsed'];free={int(j):Z for j in chart['RawFreeCoordinates']};free[0]=ONE
 for j,t in zip(coords,tokens[2:]):free[j]=(F(str(Fraction(t)))*F(2)**powers[j],F(0))
 if not globalcase:free[426]=(F(0),F(9,4)*F(native['Points'][spec['Point']]))
 expressions={int(j):terms for j,terms in chart['RawCoordinateExpressions'].items()};rawvalues={j:evaluate(terms,free) for j,terms in expressions.items()};assert rawvalues[0]==ONE and rawvalues[426]==free[426]
 CURRENT=dict(RawRoot=ROOT/'raw-gram-extraction-v2/complete',ProjectionRoot=ROOT/'affine-gram-projection-v1/complete',RawValues=rawvalues,FreeValues=free,State=state,ChartSHA256=info['ChartSHA256'],MemberHashes=hashes);rawblocks=rawindex['Levels'][str(level)]['BlocksData'];projblocks={r['OriginalBlockIndex']:r for r in projindex['Levels'][str(level)]['BlocksData']};scalings={r['OriginalBlockIndex']:r for r in m['BlockScaling']};tasks=[(r,projblocks[r['OriginalBlockIndex']],scalings.get(r['OriginalBlockIndex'])) for r in rawblocks];workers=max(1,min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),int((memory()-24*1024**3)//(4*1024**3)),len(tasks)));emit('low-original-audit-start',Key=key,Level=level,Blocks=len(tasks),Workers=workers);proofs=[];adjoint={};comp=Z
 with concurrent.futures.ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('fork')) as pool:
  pending={pool.submit(block,t) for t in tasks}
  for future in concurrent.futures.as_completed(pending):
   rec=future.result();pending.remove(future)
   for j,q in rec.pop('RawAdjoint').items():acc(adjoint,int(j),parse(q))
   comp=add(comp,parse(rec['Complementarity']));proofs.append(rec);emit('low-original-audit-progress',Key=key,BlocksDone=len(proofs),Blocks=len(tasks),OriginalNegativeBlocks=sum(p['OriginalGramPSD'].get('NegativeDirectionCertified',False) for p in proofs))
 assert kind in ['R4lower','R4upper'] and m['AllInvisibleDirectionsExactlyR4Orthogonal']
 raw_objective=read(H/'exact-r4-observable-v1.json')['RawRows'];primal=Z;rho={j:neg(q) for j,q in adjoint.items()}
 for target,coefficient in raw_objective:
  coefficient=scale(parse(coefficient),F(sign));primal=add(primal,mul(coefficient,rawvalues[target]));acc(rho,target,coefficient)
 rfree={}
 for j,q in rho.items():
  for k,t in expressions[j]:acc(rfree,int(k),mul(q,parse(t)))
 dual=rfree.get(0,Z)
 if not globalcase:dual=add(dual,mul(rfree.get(426,Z),free[426]))
 residual={j:q for j,q in rfree.items() if j!=0 and (globalcase or j!=426)};amplification=Z
 for j,q in residual.items():amplification=add(amplification,mul(q,free[j]))
 gap=add(primal,neg(dual));assert add(gap,neg(add(comp,amplification)))==Z,'Original P-D identity failed';allg=all(p['OriginalGramPSD']['PositiveSemidefiniteCertified'] for p in proofs);ally=all(p['NativeYPSD']['PositiveSemidefiniteCertified'] for p in proofs);stationarity=not residual;nativeout=(state/'out/out.txt').read_text();metrics={k:v.strip() for k,v in re.findall(r'(?m)^\s*(primalObjective|dualObjective|dualityGap|primalError|dualError)\s*=\s*([^;]+);',nativeout)};output=dict(Passed=True,Key=key,Level=level,Kind=kind,Point=spec['Point'],Blocks=len(proofs),AllOriginalGramBlocksAudited=True,NativeManifestSHA256=sha(nativepath),ExactChartSHA256=info['ChartSHA256'],SourceRawGramExtractionSHA256=gr['ExtractionSHA256'],SourceOriginalEqualityExtractionSHA256=er['ExtractionSHA256'],OriginalAdmittedEqualitiesExactlySatisfiedByCertifiedChart=True,NormalizationExactlyOne=True,FixedRadiusExactlyImposed=not globalcase,PhysicalObjectiveSign=sign,RawK=ser(mul((F(0),F(1,9)),rawvalues[26])),RawX2=ser(mul((F(0),F(2,9)),rawvalues[426])),SignedPrimalObjective=ser(primal),SignedDualObjective=ser(dual),SignedObjectiveDifference=ser(gap),PhysicalPrimalWitnessObjective=numeric(scale(primal,F(sign))),PhysicalDualBoundCandidate=numeric(scale(dual,F(sign))),OriginalMomentComplementarity=ser(comp),FreeStationarityResidual={str(j):ser(q) for j,q in residual.items()},FreeStationarityResidualL1UpperBound=str(sum((bound(q) for q in residual.values()),F(0))),StationarityResidualTimesVariable=ser(amplification),StationarityAmplificationApprox=numeric(amplification),ExactOriginalGapIdentityPassed=True,OriginalGramPSDAllCertified=allg,OriginalGramNegativeBlocks=[p['OriginalBlockIndex'] for p in proofs if p['OriginalGramPSD'].get('NegativeDirectionCertified')],OriginalGramPSDInconclusiveBlocks=[p['OriginalBlockIndex'] for p in proofs if not p['OriginalGramPSD']['PositiveSemidefiniteCertified'] and not p['OriginalGramPSD'].get('NegativeDirectionCertified')],LiftedDualPSDAllCertified=ally,ExactDualStationarityModuloOriginalEqualities=stationarity,OriginalPrimalWitnessCertified=allg,AdmittedSDPStrictDualBoundCertified=ally and stationarity,NoFullFiniteNConstraintCompletenessClaim=True,NativeTerminalMetrics=metrics,BlockProofs=sorted(proofs,key=lambda p:p['OriginalBlockIndex']),NoNegativeDirectionsClipped=True,NoScientificJobsChanged=True);return output
def main():
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 ctx.prec=1536;assert memory()>=64*1024**3,'Audit actual RAM guard';assert selftest();emit('low-original-audit-selftest-passed',NoToleranceClipping=True);tasks=read(os.environ['WARD_LOW_AUDIT_TASKS'])['Tasks']
 for spec in tasks:
  try:emit('low-original-audit-case-complete',Result=audit_case(spec))
  except Exception:emit('low-original-audit-case-error',Key=spec['Key'],Error=traceback.format_exc(),NoScientificJobsChanged=True)
 emit('low-original-audit-batch-complete',Cases=len(tasks),NoScientificJobsChanged=True)
if __name__=='__main__':main()
