"""Seed the identical full R4 SDP from its own preserved K primal state."""
import json,sys
from pathlib import Path
from fractions import Fraction

def prepare_seed(seed,m,point):
 sys.path.insert(0,str(Path(m['DataRoot'])/'science-pydeps/python-flint-0.8.0'))
 from flint import fmpq as F,arb,ctx
 from full_raw_live_checkpoint_decode_v1 import decode_group
 seed=Path(seed);capture=Path(m['WarmStartCaptureRoot']);integrity=json.loads((capture/'archive-integrity-v1.json').read_text());manifest=json.loads((capture/point/'manifest.json').read_text())
 assert integrity['Passed'] and integrity['Results'][point]['AllMemberSHA256VerifiedOnLoginHost']
 assert manifest['NativeInputManifestSHA256']==m['SourceNativeManifestSHA256'] and manifest['AllNodesArchived'] and manifest['UniqueObservedGeometry']
 assert manifest['Generation']==m['WarmStartGeneration'];generation=manifest['Generation'];grid=manifest['GridCandidates'][0];ctx.prec=1536;ctx.threads=1
 terms=m['Headers'][point].splitlines()[-1].split();assert len(terms)==488
 parse=lambda text:F(str(Fraction(text)))
 norm=sum((abs(parse(v)) for v in terms),F(0));bound=max(F(1),norm);power=int(bound.p).bit_length()-int(bound.q).bit_length()
 if F(2)**power<bound:power+=1
 dual_scale=F(2)**(power+4);x=None;seen=set();regularization=F(2)**-20
 def decimal(q):return '0' if not q else arb(q).str(260,radius=False)
 for group,source in sorted(manifest['Sources'].items(),key=lambda z:int(z[0])):
  vector,arrays,corrections,proof=decode_group(source['Directory'],point,int(group),generation,m['Orders'],488,grid,F)
  assert proof['CanonicalXHash']==integrity['Results'][point]['CanonicalXHash']
  if x is None:
   x=vector;(seed/'x.txt').write_text('488 1\n'+'\n'.join(decimal(q) for q in x)+'\n')
  else:assert x==vector
  for bi in proof['Blocks']:
   assert bi not in seen;seen.add(bi);a=arrays['X',bi];n=m['Orders'][bi];assert len(a)==n
   epsilon=regularization*max([F(1)]+[abs(a[i][i]) for i in range(n)])
   with (seed/('X_matrix_'+str(bi)+'.txt')).open('w') as stream:
    stream.write(str(n)+' '+str(n)+'\n')
    for i in range(n):stream.write(' '.join(decimal(a[i][j]+(epsilon if i==j else F(0))) for j in range(n))+'\n')
   with (seed/('Y_matrix_'+str(bi)+'.txt')).open('w') as stream:
    stream.write(str(n)+' '+str(n)+'\n')
    diagonal=decimal(dual_scale)
    for i in range(n):stream.write(' '.join(diagonal if i==j else '0' for j in range(n))+'\n')
 assert seen==set(range(348)) and len(x)==488
 (seed/'block_timings').write_text('\n'.join(str(n*n*n) for n in m['Orders'])+'\n')
 value=parse(m['ObjectiveOffsets'][point])+sum((parse(t)*q for t,q in zip(terms,x)),F(0))
 proof=dict(Passed=True,Point=point,Source='same-point-preserved-K-full-primal-checkpoint',Generation=generation,Blocks=348,Variables=488,NativePrecisionBits=512,
  SameObjectiveAndConstraints=True,NoObjectiveScalingApplied=True,KRemainsFree=True,PrimalXDiagonalRegularization=str(regularization),DualIdentityScale=str(dual_scale),
  NativePrimalObjectiveAtWarmX=decimal(value),OldKDualNotReusedForNewObjective=True,PhysicalBoundCertified=False)
 (seed/'warm-seed-proof.json').write_text(json.dumps(proof,separators=(',',':')))
 return proof
