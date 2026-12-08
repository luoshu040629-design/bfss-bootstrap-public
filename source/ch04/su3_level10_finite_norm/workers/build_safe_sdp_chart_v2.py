"""Construct the full finite-outer equality kernel modulo two Gram-null gauges."""
import time,traceback
import safe_sdp_common as C
from safe_sdp_common import *
started=time.monotonic();S.mkdir(exist_ok=True)
try:
 exact=checked(F/'finite-ward-exact-gaps-v1/result.json','633b50d839a59754a74e288903a02fb9d245a9b4c0217d62dd8a61c440c09028');assert exact['ExactRankGapCertified'] and exact['AdditionalIndependentEqualities']==3
 fixed=read(F/'finite-ward-gap-physical-fixed-v1/result.json');assert fixed['Passed'] and fixed['AllOldPhysicalFreeCoordinatesUnchanged'] and fixed['OriginalGapProofSHA256']==sha(F/'finite-ward-exact-gaps-v1/result.json')
 kp=__import__('pathlib').Path(fixed['Groups'][0]['KernelPath']);assert sha(kp)==fixed['Groups'][0]['KernelSHA256'];u,_=vectors(kp);assert len(u)==3
 residual={}
 for group in sorted(exact['Groups'],key=lambda g:g['GroupID']):
  p=__import__('pathlib').Path(group['KernelPath']);assert sha(p)==group['KernelSHA256'];v,data=vectors(p);width=len(v);offset=sum(len(g) for g in residual.get('_groups',[]))
  for row in data['NonzeroFullSystemRows']:
   residual.setdefault(row['Row'],[Z]*3)[offset:offset+width]=[q2(q) for q in row['Values']]
  residual.setdefault('_groups',[]).append(v)
 residual.pop('_groups');kr=read(F/'critical-finite-gram-kernels-v1/results/702.json');assert kr['Passed'] and kr['ExactGramKernelDimension']==1 and kr['AllFiniteGramFormsExactlyReplayed'] and kr['AllFiniteOuterWardRowsExactlyReplayed']
 dp=__import__('pathlib').Path(kr['KernelPath']);assert sha(dp)==kr['KernelSHA256']=='236197079563eb01a7d2ef98e112c132b5571a21849a3383ea35bad37c91307e';vv,data=vectors(dp);d=vv[0];dr={j:q2(q) for j,q in data['FullWardResiduals'][0]}
 witness=[5782,5783,6371];left=[list(residual[j])+[dr.get(j,Z)] for j in witness]
 for col in range(3):
  p=next(i for i in range(col,3) if left[i][col]!=Z);left[col],left[p]=left[p],left[col];a=inv(left[col][col]);left[col]=[mul(a,q) for q in left[col]]
  for i in range(3):
   if i==col:continue
   a=left[i][col];left[i]=[add(x,neg(mul(a,y))) for x,y in zip(left[i],left[col])]
 alpha=[left[i][-1] for i in range(3)]
 for j in set(residual)|set(dr):
  total=Z
  for a,b in zip(residual.get(j,[Z]*3),alpha):total=add(total,mul(a,b))
  assert total==dr.get(j,Z)
 drop=next(i for i,q in enumerate(alpha) if q!=Z);keep=[i for i in range(3) if i!=drop]
 physical=checked(D/'global-Ward/physical-coordinates-index.json','805c5695122d7abafccf2fcc3e78290700603c923f33b1891436958013c5a4e4');oldfree=physical['PhysicalFreeOriginalCoordinates']
 assert all(u0.get(j,Z)==Z for u0 in u for j in oldfree)
 assert all(d.get(j,Z)==Z for j in (0,26,426,6609))
 remainder={}
 for j in range(6654):
  q=d.get(j,Z)
  for a,v in zip(alpha,u):q=add(q,neg(mul(a,v.get(j,Z))))
  remainder[j]=q
 expected={j:d.get(j,Z) for j in oldfree}
 for ex in physical['Exchanges']:
  q=Z
  for j,text in ex['OldFreeCoordinateBackmap']:q=add(q,mul(q2(text),expected[j]))
  expected[ex['ReplacedOldFreeCoordinate']]=q
 el=checked(D/'global-Ward/global-elimination-index.json','8d997fd680f4b6ccf0b5534d88b55642f9d388b49451c7bf2b7cfa6bf3404f12')
 for co in el['Components']:
  path=R/co['Path'];assert sha(path)==co['SHA256']
  with gzip.open(path,'rt') as stream:
   next(stream)
   for line in stream:
    row=json.loads(line);q=Z
    for j,text in row['Entries']:
     if expected[j]!=Z:q=add(q,mul(q2(text),expected[j]))
    expected[row['Coordinate']]=q
 assert all(expected[j]==remainder[j] for j in range(6654)),'Gram-null gauge does not admit claimed full-kernel decomposition'
 cfg=read(F/'config.json');model=read(F/'index.json');oldinput=checked(P/'centered-v1/input-manifest.json','7480519bc16c0e6ffdbf01db8aadc6ed9bd5cb8c281278f269ae17de876d5a01')
 terminal=checked(P/'pilot-v2/terminal-state-manifest.json','544289186be73ee7cd54170078295b749921fc86d7f1d998f0091bfcd47c26a9');assert terminal['SourceJobID']=='17169794'
 out=dict(Passed=True,Representation='old exact full-equality physical chart plus two finite-outer kernel directions; quotient by one extra Gram-null extension',RawMoments=6654,FiniteOuterEqualityRank=1312,OriginalFullEqualityRank=1315,OriginalVariables=5336,Variables=5338,PhaseIVariables=5339,Point='0.450',DroppedGapDirection=drop,RetainedGapDirections=keep,Directions=[[[j,ser(q)] for j,q in sorted(u[k].items())] for k in keep],GaugeDirection=[[j,ser(q)] for j,q in sorted(d.items())],GaugeGapCoordinates=[ser(q) for q in alpha],ExactGaugeDecompositionReplayed=True,SafeKernelSpanCompleteFromExactRankGap=True,AllOldPhysicalFreeCoordinatesUnchanged=True,PhysicalTargets=[0,26,426],AdditionalPhysicalConstraintsImposed=False,OldFiniteGaugeCoordinate=6609,BaseInputSHA256=sha(P/'centered-v1/input-manifest.json'),SourceTerminalSHA256=sha(P/'pilot-v2/terminal-state-manifest.json'),Sources={str(p):sha(p) for p in [F/'config.json',F/'index.json',F/'finite-ward-exact-gaps-v1/result.json',F/'finite-ward-gap-physical-fixed-v1/result.json',kp,dp,D/'global-Ward/physical-coordinates-index.json']},NumericalBoundCertified=False,Seconds=time.monotonic()-started)
 save(S/'chart.json',out);print(json.dumps({k:v for k,v in out.items() if k not in ('Directions','GaugeDirection','Sources')}),flush=True)
except BaseException:save(S/'chart-error.json',dict(Error=traceback.format_exc()));raise
