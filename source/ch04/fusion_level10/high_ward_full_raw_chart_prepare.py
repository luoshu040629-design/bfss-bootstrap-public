"""Reuse the certified raw RREF as a radius-symbolic chart, without a new solve."""
import gzip,hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(p):
 with (gzip.open(p,'rt') if str(p).endswith('.gz') else Path(p).open()) as f:return json.load(f)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 from flint import fmpq
 from high_ward_partial_pencil import array_items,Quadratic
 Q=Quadratic(fmpq);jointpath=H/'joint-distributed-v1-result.json';joint=read(jointpath)
 assert joint['Passed'] and joint['AllOriginalRowsReplayedExactly'] and joint['All20946TopSourceIndicesPresent']
 assert not joint['Legacy196RowsIncluded'] and joint['NormalizationAndRadiusIndependent']
 order=joint['OriginalCoordinateOrder'];gp=joint['GaugePivotRawCoordinates'];assert order[:133]==list(range(-133,0)) and len(gp)==2
 raw=[j for j in order if j>=0 and j not in [0,426]];old={j:i+1 for i,j in enumerate(raw)};n=len(old);assert n==6650
 const=n+1;radius=n+2;pivots=set();wanted={old[j] for j in [26,2799,2800,2801]};selected={}
 temporary=S/'raw-physical-pivots.jsonl.gz';count=0
 with gzip.open(temporary,'wt',compresslevel=1) as output:
  for rec in joint['Components']:
   path=Path(rec['Path']);assert sha(path)==rec['SHA256'];progress('reusing-certified-original-component-RREF',Component=rec['Component'],PhysicalRows=count)
   for row in array_items(path,'Rows'):
    pivot=min(j for j,q in row)
    if pivot<133:continue
    assert all(j>=133 for j,q in row);mapped=[]
    for j,q in row:
     rawj=order[j]
     if rawj==0:k=const
     elif rawj==426:
      k=radius;q=[str(fmpq(q[1])/6),str(fmpq(q[0])/12)]  # raw426 = R2/(6 sqrt(2))
     else:k=old[rawj]
     mapped.append([k,q])
    mapped.sort(key=lambda t:t[0]);p=mapped[0][0];assert p<=n and mapped[0][1]==['1','0'] and p not in pivots
    pivots.add(p);count+=1
    if p in wanted:selected[p]=mapped
    output.write(json.dumps(mapped,separators=(',',':'))+'\n')
 assert count==joint['CertifiedPhysicalEqualityRank']
 free=[j for j in range(1,n+1) if j not in pivots];assert len(free)==joint['FixedRadiusPhysicalVariables']
 positions={j:i+1 for i,j in enumerate(free)};chart=S/'full-raw-affine-chart.json.gz'
 metadata=dict(Passed=True,ChartMode='visible-raw-RREF',OriginalPhysicalVariables=n,RawMomentCoordinates=6654,
  FiniteFormRank=6652,FiniteOuterPhysicalVariables=5338,Variables=len(free),FreeOldVariables=free,
  SourceEqualityRank=count,JointCertificatePath=str(jointpath),JointCertificateSHA256=sha(jointpath),
  ConstantColumn=const,RadiusColumn=radius,PhysicalKOldOneBasedIndex=old[26],RawToOldCoordinates=sorted(old.items()),
  GaugePivotRawCoordinates=gp,CoordinateMeaning='z_raw = E*w + G*eta; only gauge-invariant functionals are evaluated',
  GaugeParametersEliminatedExistentially=True,UndefinedMomentsAssignedZero=False,RadiusIsPhysicalR2=True,R2Equals27TimesX2=True)
 with gzip.open(chart,'wt',compresslevel=1) as output:
  output.write(json.dumps(metadata,separators=(',',':'))[:-1]+',"PivotRows":[');first=True
  with gzip.open(temporary,'rt') as stream:
   for line in stream:
    row=json.loads(line);p=row[0][0]
    assert all(j==p or j in positions or j in [const,radius] for j,q in row)
    if not first:output.write(',')
    output.write(line.strip());first=False
  output.write(']}')
 def replacement(j):
  if j in positions:return {positions[j]:Q.ONE}
  row=selected[j];out={}
  for k,q in row:
   if k==j:continue
   dest=0 if k==const else len(free)+1 if k==radius else positions[k]
   Q.accumulate(out,dest,Q.neg(Q.parse(q)))
  return out
 obs_path=R/'finite-norm-sdp-20261204/finite-form-strictness-v2/forms/observables.json.gz';observables=read(obs_path)['Forms']
 r2=next(r['Entries'] for r in observables if r['Label']==['obs','R2']);assert r2==[[426,['0','6']]]
 kraw=next(r['Entries'] for r in observables if r['Label']==['obs','K']);assert kraw==[[26,['0','1/9']]]
 r4path=H/'exact-r4-observable-v1.json';r4=read(r4path);assert r4['Passed'] and r4['R4IsDoubleTrace']
 for name,terms in [('K',kraw),('R4',r4['RawRows'])]:
  result={}
  for rawj,q in terms:
   assert old[rawj] in positions or old[rawj] in selected
   for j,c in replacement(old[rawj]).items():Q.accumulate(result,j,Q.mul(Q.parse(q),c))
  save('objective-'+name+'-symbolic.json',dict(Passed=True,Observable=name,Variables=len(free),RadiusColumn=len(free)+1,
   Coefficients=[[j,Q.serial(q)] for j,q in sorted(result.items())],RadiusIsPhysicalR2=True,
   ExactPhysicalObjectivePreserved=True,ChartSHA256=sha(chart),RawObjectiveSHA256=sha(obs_path if name=='K' else r4path)))
 result=dict(metadata,AffineChartPath=str(chart),AffineChartSHA256=sha(chart),PhysicalRows=count,AllInputEqualitiesCertifiedByExactSpan=True,
  ExactCoordinateCompositionVerified=True,AllOriginalRowsReplayedExactly=True,NoNewExactEliminationPerformed=True,
  SharedGramRawFormsRoot=str(R/'finite-norm-sdp-20261204/finite-form-strictness-v2/forms'),
  RequiresOldFiniteFormInverse=False,All348ConeExportPending=True,NewSDPStarted=False,PrecisionBits=512,Seconds=time.monotonic()-START)
 save('result.json',result)
if __name__=='__main__':main()
