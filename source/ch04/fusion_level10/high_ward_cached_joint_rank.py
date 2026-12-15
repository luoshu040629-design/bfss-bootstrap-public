"""Adopt a completed exact raw span while reusing every affine cache row needed."""
import hashlib,json,os,sys,time
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for block in iter(lambda:f.read(1024**2),b''):h.update(block)
 return h.hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def serial(row):return [[j,[str(x) for x in q]] for j,q in sorted(row.items())]
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_disconnected_rref import exact_rref,native_regression
 from high_ward_streamed_rows import read_selected
 from high_ward_verified_raw_selection import admit
 from high_ward_joint_nuisance import physical_consequences
 cfg=read(HERE/'general-task.json');workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
 save('native-block-gate.json',native_regression())
 certpath=H/cfg['RawSelectionPath'];assert sha(certpath)==cfg['RawSelectionSHA256'];cert=read(certpath)
 sources=[];sectors=[]
 for tag,count in [('015',163),('231',315),('123',664)]:
  receipt=read(H/('homogeneous-'+tag+'-complete-v1.json'));assert receipt['Passed'] and receipt['SourceCoverageComplete']
  sources.extend(receipt['Sources']);sectors.extend([tag]*(2*count))
 for rec in sources:assert sha(rec['Path'])==rec['SHA256']
 chosen=admit(cert,sources,2284);assert len(chosen)==1100
 old=read(H/'general-completed-joint-rank-v1-submission.json')
 assert old['ArchiveSHA256']==cfg['AffineCacheSourceArchiveSHA256'] and old['Node']==os.uname().nodename
 original=Path(old['OutputRoot'])/'restricted-completed-joint-rows.json'
 assert original.stat().st_size==cfg['AffineCacheBytes']
 retained=S/'prior-affine-cache.retained'
 if not retained.exists():os.link(str(original),str(retained))
 assert os.stat(str(original)).st_ino==os.stat(str(retained)).st_ino
 before=retained.stat();progress('streaming-certified-subset-from-existing-affine-cache',SelectedRows=len(chosen),OriginalRows=2284)
 def convert(raw):
  row={}
  for j,q in raw:
   assert isinstance(j,int) and -133<=j<=6656 and j not in row and len(q)==2
   value=tuple(F(x) for x in q)
   if any(value):row[j]=value
  return row
 data,meta,cache=read_selected(retained,chosen,convert,
  lambda **d:progress('streaming-certified-subset-from-existing-affine-cache',**d))
 after=retained.stat();assert before.st_size==after.st_size==cache['FileBytes']==cfg['AffineCacheBytes']
 assert before.st_mtime_ns==after.st_mtime_ns and meta['Passed']
 assert meta['Sources']==sources and meta['SourceSectors']==sectors and cache['InputRows']==2284
 assert meta['PriorPhysicalRank']==2623 and meta['AuxiliaryColumns']==list(range(-133,-2))
 assert meta['HiddenNullActionColumns']==[-2,-1] and meta['ReleasedColumns']==[6654,6655,6656]
 assert meta['ThreeReleasedFormalDirectionsRestored'] and meta['NoAuxiliaryOrNullParameterSetToZero']
 assert meta['Old196CoupledRowsNotAssumedAdmitted']
 save('affine-cache-reuse-proof.json',dict(**cache,RawSpanCertificate=str(certpath),RawSpanSHA256=cfg['RawSelectionSHA256'],
  CacheOriginalPath=str(original),CacheRetainedHardLink=str(retained),SameInodeVerified=True,
  CacheProducerArchiveSHA256=old['ArchiveSHA256'],AllSourceHashesAndRowOrderVerified=True,
  AllAuxiliaryAndNullAndReleasedColumnsPreserved=True,NoAffineSubstitutionRepeated=True))
 progress('exact-joint-rref-of-certified-cached-subset',Rows=len(data))
 reduced,proof=exact_rref(data,threads=workers);physical,nuisance=physical_consequences(reduced)
 basis=dict(Passed=True,Rows=[serial(row) for row in reduced],Proof=proof,Sources=sources,
  PhysicalRows=len(physical),NuisanceRows=len(nuisance),NuisanceRowsRetainedForFutureCohorts=True,
  RawInputRows=2284,SelectedCachedRows=1100,RawSpanSHA256=cfg['RawSelectionSHA256'],
  AffineCacheSHA256=cache['FileSHA256'],PriorPhysicalRank=2623,
  CoordinateUniverse='raw6654+aux131+restored3+hidden-null2',AllOriginalRowsSpannedExactly=True)
 save('complete-joint-echelon.json',basis)
 save('certified-completed-physical-basis.json',dict(Passed=True,Rows=[serial(row) for row in physical],Proof=proof,Sources=sources,
  PriorExactRank=2623,AdditionalIndependentPhysicalRows=len(physical),CombinedExactRank=2623+len(physical),
  JointNewRowRank=len(reduced),EliminatedNuisanceRank=len(nuisance),AllOriginalRowsSpannedExactly=True,
  RawInputRows=2284,SelectedCachedRows=1100,UnadmittedLegacyCouplingsUsed=False,
  RawSpanSHA256=cfg['RawSelectionSHA256'],AffineCacheSHA256=cache['FileSHA256'],
  ConditionalWeakDomainAssumptionsUnchanged=True,PhysicalDomainCertifiedUnconditionally=False,
  FullLevel19ClosureClaim=False))
 save('result.json',dict(Passed=True,CachedAffineSubsetAdopted=True,RawInputRows=2284,SelectedCachedRows=1100,
  AllOriginalRowsSpannedExactly=True,PriorPhysicalRank=2623,CertifiedPhysicalRank=2623+len(physical),
  CertifiedAdditionalPhysicalRank=len(physical),JointNewRowRank=len(reduced),NuisanceRank=len(nuisance),
  CompleteEchelonSHA256=sha(S/'complete-joint-echelon.json'),PhysicalBasisSHA256=sha(S/'certified-completed-physical-basis.json'),
  AffineCacheSHA256=cache['FileSHA256'],NoScientificSourceWorkerStopped=True,
  NoAffineSubstitutionRepeated=True,NoLegacyCouplingDomainAdmissionPromoted=True,
  NoNewSDPOrIslandClaim=True,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
