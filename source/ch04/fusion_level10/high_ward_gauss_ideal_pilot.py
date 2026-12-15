"""Finite C121*G pilot using three existing singlet-vector XP2 rows.

This verifies a limited ideal slice, not the entire generator ideal.
"""
import gzip,hashlib,json,multiprocessing,os,sys,time
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic();E=None;K=None;W=None;G=[];CC=[];PSI=None;TARGETS={};COEFFS={}
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for block in iter(lambda:f.read(1024**2),b''):h.update(block)
 return h.hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def right_poly(si):
 Q=E.Q;out={}
 for a,b,c in CC:
  psi=K.symbols.component(PSI,0,a,si)
  for m,q in W.product(psi,G[b]).items():W.P.addto(out,m,Q.mul(c,q))
 return W.P.clean(out)
def algebra_check(alpha):
 from high_ward_row_action import RowSuperderivation
 action=RowSuperderivation(E.generators[alpha],W);sizes=[]
 for poly in G:
  value=action.apply(poly);assert not value,'Physical Gauss generator does not commute with Q'
  sizes.append(len(poly))
 return dict(Alpha=alpha,GaussComponents=len(G),AllExactBracketsZero=True)
def spin_check(si):
 Q=E.Q;poly=right_poly(si);assert all(tuple(map(len,m)) in {(1,1,1),(0,0,3)} for m in poly)
 for grade,target in TARGETS.items():
  actual={m:q for m,q in poly.items() if tuple(map(len,m))==grade};expected={}
  for i,c in enumerate(COEFFS[grade]):
   if not any(c):continue
   for m,q in K.symbols.component(target,i,0,si).items():W.P.addto(expected,m,Q.mul(c,q))
  assert W.P.clean(expected)==actual,'Right ψG covariant decomposition fails away from its highest component'
 return dict(SpinComponent=si,Monomials=len(poly),AllGradesExactlyReplayed=True)
def main():
 global E,K,W,G,CC,PSI,TARGETS,COEFFS
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_gram_scope import action_grades
 K=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as ward
 W=ward;E=GramTransport(K,W,CoefficientOracle(K,W),cache_directory=S/'action-cache');Q=E.Q
 path=R/'physical-ward-coordinate-Gauss.json';gauss=read(path)
 assert gauss['Passed'] and gauss['ExactMonomialReplay']
 K.coords['Gauss']=[(r,Q.parse(r['Coefficient'])) for r in gauss['Coordinates'] if any(Q.parse(r['Coefficient']))]
 G=[K.generator('Gauss',ci,0) for ci in range(8)]
 PSI=next(sid for sid,s in E.by_id.items() if s['Grade']==[0,0,1] and s['Color']==[1,1] and s['Spin']==[0,0,0,1])
 vertex=E.vertices['color',(1,1),(1,1),(0,0)];CC=list(E.sym.vertex_component(vertex,1,0));assert CC
 selection_paths={
  '231':H/'general-source-231-join-v2-complete/selected-source-basis.json',
  '123':H/'general-source-123-plan-v1-complete/selected-source-basis.json'}
 matches={};left=None
 for tag,path in selection_paths.items():
  basis=read(path);assert basis['Passed'];records=[]
  for i,r in enumerate(basis['SelectedSources']):
   c=r['Channel']
   if c['LeftColor']==[0,0] and c['LeftSpin']==[1,0,0,0] and c['RightSpin']==[0,0,0,1]:
    assert c['LeftGrade']==[1,2,0] and c['LeftRows']==3
    left=left or c['LeftSector'];assert left==c['LeftSector'];records.append((i,r))
  assert len(records)==(12 if tag=='231' else 3);matches[tag]=records
  TARGETS[(1,1,1) if tag=='231' else (0,0,3)]=records[0][1]['Channel']['RightSector']
 hw=E.hw('spin',(0,0,0,1));poly=right_poly(hw);assert poly
 assert all(tuple(map(len,m)) in TARGETS for m in poly),'Unexpected ψG contact; none was discarded'
 progress('projecting-full-psi-gauss-covariant')
 for grade,target in TARGETS.items():
  meta=E.sym.sector(target);polys=[K.symbols.component(target,i,0,hw) for i in range(meta['PBWRows'])]
  coeffs,checks=K.legacy.S.solve_and_replay(polys,{m:q for m,q in poly.items() if tuple(map(len,m))==grade})
  COEFFS[grade]=coeffs
  save('psi-gauss-'+''.join(map(str,grade))+'.json',dict(Passed=True,Sector=target,
   Coefficients=[Q.serial(q) for q in coeffs],AllPolynomialCoefficientsReplayed=True,MonomialChecks=checks))
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
 progress('checking-all-Q-G-brackets-and-spin-components')
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  algebra=list(pool.imap(algebra_check,range(16)));spin=list(pool.imap(spin_check,range(16)))
 save('ideal-algebra-gate.json',dict(Passed=True,All128QGaussBracketsExactlyZero=True,
  All16PsiGaussComponentsExactlyReplayed=True,GaussSourceSHA256=sha(R/'physical-ward-coordinate-Gauss.json'),
  Checks=algebra,SpinChecks=spin,NoContactTermDiscarded=True))
 # Full C*G differs from its weight-19 symbol by lower sources covered by
 # the same exact lower-source closure used by homogeneous production.
 lowerpath=H/'general-lower-contact-rank-v1-complete/lower-contact-span-proof.json';lower=read(lowerpath)
 assert lower['Passed'] and lower['AllRowsExactlyReplayed'] and lower['AllLowerContactWardRowsIncluded']
 from high_ward_native_q2 import activate
 import ward_auxiliary as A
 save('native-field-gate.json',activate(A))
 rawrows={};inputs=[]
 for tag in ['231','123']:
  receipt=read(H/('homogeneous-'+tag+'-complete-v1.json'));needed={i for i,r in matches[tag]};seen=set()
  for rec in receipt['Sources']:
   path=Path(rec['Path']);assert sha(path)==rec['SHA256'];raw=read(path)
   for k,i in enumerate(raw['SelectedSourceIndices']):
    if i in needed:
     rawrows[tag,i]=[{j:A.parse(q) for j,q in raw['Rows'][2*k+part]} for part in [0,1]];seen.add(i)
   inputs.append(rec)
  assert seen==needed
 candidates=[{} for _ in range(6)]
 for tag,grade in [('231',(1,1,1)),('123',(0,0,3))]:
  for i,r in matches[tag]:
   c=COEFFS[grade][r['RightRow']];real=A.parse([str(x) for x in c[:2]]);imag=A.parse([str(x) for x in c[2:]])
   re,im=rawrows[tag,i];j=2*r['LeftRow']
   A.axpy(candidates[j],re,real);A.axpy(candidates[j],im,(-imag[0],-imag[1]))
   A.axpy(candidates[j+1],re,imag);A.axpy(candidates[j+1],im,real)
 used={j for row in candidates for j in row};assert all(j<6654 for j in used)
 D=R/'full-generation-20261130/contact-repair-v2';FROOT=R/'finite-norm-sdp-20261204'
 el=read(D/'global-Ward/global-elimination-index.json');assert el['Passed'] and el['IndependentEqualityRank']==1315
 back={};free=set(el['FreeOriginalCoordinates']);progress('loading-only-needed-affine-coordinate-rows',UsedRawCoordinates=len(used))
 for rec in el['Components']:
  path=R/rec['Path'];assert sha(path)==rec['SHA256']
  with gzip.open(path,'rt') as f:
   next(f)
   for line in f:
    d=json.loads(line)
    if d['Coordinate'] in used:back[d['Coordinate']]={j:A.parse(q) for j,q in d['Entries']}
 fixed=read(FROOT/'finite-ward-gap-physical-fixed-v1/result.json');kpath=Path(fixed['Groups'][0]['KernelPath'])
 assert fixed['Passed'] and sha(kpath)==fixed['Groups'][0]['KernelSHA256']
 with gzip.open(kpath,'rt') as f:released=[{j:A.parse(q) for j,q in v} for v in json.load(f)['Vectors']]
 assert len(released)==3
 finite=read(H.parent/'finite-norm-sdp-20261204/finite-moment-coordinates.json');safe=read(FROOT/'finite-ward-sdp-v1/chart.json')
 gauges=[{j:A.parse(q) for j,q in v} for v in [finite['Direction'],safe['GaugeDirection']]]
 path=H/'general-stageA-rank-join-v1-complete/incremental-affine-equalities.json'
 assert sha(path)=='dc56afed698905a1b69cf601b88cf42e807b8ea3620f36b24d0f256bd2ce9887'
 base=read(path);assert base['Passed'];basis=[{j:A.parse(q) for j,q in row} for row in base['Rows']];basis.sort(key=min)
 assert len(basis)==1258
 from high_ward_shared_restriction import substitute,reduce_rows
 from high_ward_joint_nuisance import attach_actions
 residuals=[];progress('exact-zero-increment-check-against-stageA-2570')
 for row in candidates:
  restricted,actions=substitute(row,back,free,released,gauges,A)
  residual=attach_actions(reduce_rows(restricted,basis,A),{},actions,A)
  residuals.append([[j,[str(q[0]),str(q[1])]] for j,q in sorted(residual.items())])
 grades=sorted(action_grades((1,2,1),third=True));growth=lambda g:F(g[0])+F(g[1],2)
 domain=all(2*growth(g)<9 for g in [(1,2,1)]+grades)
 save('gauss-ideal-zero-increment-proof.json',dict(Passed=True,SourceMultiplierGrade=[1,2,1],
  SingletVectorLeftRows=3,RealCandidateEquations=6,StageAPhysicalRank=2570,ResidualRows=residuals,
  ZeroIncrementConfirmed=not any(residuals),ExactQGaussCommutationReplayed=True,
  ExactPsiGaussDecompositionAllSpinComponentsReplayed=True,LowerSourceClosureSHA256=sha(lowerpath),
  OriginalWardInputs=inputs,ThreeReleasedFormalDirectionsRestored=True,TwoHiddenNullActionsRetained=True,
  ActionMultiplierGrades=[list(g) for g in grades],ConservativeMultiplierGrowth=[str(growth(g)) for g in grades],
  AllMultipliersL2UnderExistingClusterEstimates=domain,PhysicalDomainCertifiedUnconditionally=False,
  WholeGeneratorIdealCovered=False,OtherColorSpinChannelsNotTested=True,
  GlobalSourcePruningAuthorized=False,NoScientificSourceJobsChanged=True))
 save('result.json',dict(Passed=True,GaussIdealPilotCompleted=True,ZeroIncrementConfirmed=not any(residuals),
  LeftRows=3,RealRows=6,StageAPhysicalRank=2570,All128QGaussBracketsExactlyZero=True,
  All16PsiGaussComponentsExactlyReplayed=True,AllRequiredMultipliersL2UnderAssumptions=domain,
  GlobalSourcePruningAuthorized=False,WholeGeneratorIdealCovered=False,
  ZeroIncrementProofSHA256=sha(S/'gauss-ideal-zero-increment-proof.json'),Seconds=time.monotonic()-START))
if __name__=='__main__':main()
