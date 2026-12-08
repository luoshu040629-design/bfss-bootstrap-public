"""Use the frozen public modular algebra on the supplied Gram/Ward form span.

Ward forms remain symbolic coordinates here. No unadmitted Ward relation is
set to zero and no SDP is produced. The output preserves their full back-map.
"""
import datetime,hashlib,json,os,resource,time,traceback
from pathlib import Path
import numpy as np
from su3_full_20261121 import pairing as Pa
from su3_full_20261121.vendor.bfss import reduction as Re

R=Path(os.environ['SU3_ROOT']);G=R/'partial146-modular-stage';W=R/'ward-input-stage-20261124'
S=R/'cached-form-reduction-20261124';JOB=os.environ.get('SLURM_JOB_ID','local');K=2048

def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for x in iter(lambda:f.read(4*1024*1024),b''):h.update(x)
 return h.hexdigest()
def save(p,d):
 p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.'+JOB+'.tmp')
 t.write_text(json.dumps(d,indent=2));t.replace(p)
def report(phase,**kw):
 d=dict(Time=datetime.datetime.now().isoformat(),JobID=JOB,Phase=phase,
        PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,SDPReady=False,**kw)
 save(S/'progress.json',d);print(json.dumps(d),flush=True)
def main():
 S.mkdir(parents=True,exist_ok=True)
 assert digest(Path(Re.__file__))=='a2d4a7b36716fa2c8905404a881c8f404ee7a51afd9d226e04f015d4f0d87b1d'
 manifest=json.loads((G/'manifest.json').read_text());assert len(manifest['tasks'])==146
 report('verifying-all-input-artifacts')
 labels=[];inputs=[];ward_count=0
 for family in ('H','gauss','J','Q'):
  summary=json.loads((W/(family+'-projection-summary.json')).read_text())
  assert summary['K']==K and summary['PrimeIndices']==[0,1,2]
  family_count=0
  for path in sorted((W/'projections').glob(family+'-*/labels.json')):
   info=json.loads(path.read_text());forms=info['Forms'];family_count+=len(forms)
   files=[]
   for pi in range(3):
    data=path.parent/('prime-%d-K%d.npy'%(pi,K));meta=json.loads(data.with_suffix('.json').read_text())
    assert meta['Signature']==info['Signature'] and meta['SHA256']==digest(data)
    a=np.load(data,mmap_mode='r',allow_pickle=False);assert a.shape==(len(forms),4,K) and a.dtype==np.int32
    assert meta['Seed']==20261121;files.append(str(data))
   inputs.append(dict(Kind='ward',Start=len(labels),Count=len(forms),Files=files))
   labels.extend(dict(Kind='ward',Family=family,Frame=info['Frame'],**form) for form in forms)
  assert family_count==summary['Forms'];ward_count+=family_count
 identity_index=len(labels);labels.append(dict(Kind='one'))
 ps=Pa.primes(3)
 for task in manifest['tasks']:
  fid=task['frame_id'];n=task['order'];count=n*(n+1)//2
  marker=json.loads((G/'completed'/('gram-'+fid+'.json')).read_text())
  assert marker['Functionals']==K
  files=[]
  for pi in range(3):
   data=G/'projections'/('gram-'+fid+'.prime%d.npy'%pi);meta=marker['Projections'][pi]
   assert meta.get('SHA256',meta.get('DataSHA256'))==digest(data),(fid,pi)
   assert list(meta['Prime'])==list(ps[pi])
   a=np.load(data,mmap_mode='r',allow_pickle=False);assert a.shape==(count,2,K) and a.dtype==np.int32
   files.append(str(data))
  inputs.append(dict(Kind='gram',Start=len(labels),Count=count,Files=files))
  labels.extend(dict(Kind='entry',Frame=fid,Weight=task['weight'],I=i,J=j) for i in range(n) for j in range(i,n))
 sig=hashlib.sha256(json.dumps(dict(Labels=labels,Inputs=inputs,ManifestSHA256=digest(G/'manifest.json')),sort_keys=True).encode()).hexdigest()
 save(S/'form-inventory.json',dict(Signature=sig,Labels=labels,Inputs=inputs,IdentityForm=identity_index,
      WardForms=ward_count,GramBlocks=146,K=K,Seed=20261121,Scope='symbolic form span; no Ward form set to zero',DomainAdmissionPending=True))
 piv=None;rank=None;records=[]
 for pi in range(3):
  report('assembling-cached-prime',PrimeIndex=pi,Forms=len(labels),WardForms=ward_count)
  arr=np.zeros((len(labels),4,K),dtype=np.int32);arr[identity_index,0,:]=1
  for item in inputs:
   a=np.load(item['Files'][pi],mmap_mode='r',allow_pickle=False);lo=item['Start'];hi=lo+item['Count']
   if item['Kind']=='ward':arr[lo:hi]=a
   else:arr[lo:hi,0]=a[:,0];arr[lo:hi,2]=a[:,1]
  Vs=Re._images([arr],[ps[pi]],K)[0];del arr
  p=ps[pi][0]
  report('public-modular-pivots',PrimeIndex=pi,Embedding='+sqrt2',Rows=len(Vs[0]),K=K)
  current,pcols=Re._pivots(Vs[0],p)
  if piv is None:piv=current;rank=len(piv)
  assert current==piv,'Pivot structure differs across primes'
  report('public-modular-pivots',PrimeIndex=pi,Embedding='-sqrt2',Rank=rank,Rows=len(Vs[1]),K=K)
  other,_=Re._pivots(Vs[1],p);assert other==piv,'Pivot structure differs across embeddings'
  if rank>K-64:
   save(S/'projection-extension-request.json',dict(Reason='rank-near-functional-limit',KRequired=2*K,
          ExistingK=K,Rank=rank,PrimesRequired=[0],Signature=sig))
   report('needs-more-functionals',Rank=rank,KRequired=2*K);return
  K1=rank+64
  assert Re._pivots(Vs[0][:,:K1],p)[0]==piv
  report('public-modular-back-map',PrimeIndex=pi,Rank=rank,K=K1)
  coeff=Re._coefficients([v[:,:K1] for v in Vs],ps[pi],piv,np.arange(len(Vs[0])),list(range(rank)),np.random.default_rng(20261122))
  path=S/('all-form-coefficients-prime%d.npz'%pi);tmp=path.with_name(path.name+'.'+JOB+'.tmp')
  with tmp.open('wb') as f:np.savez_compressed(f,Rational=coeff[0],Sqrt2=coeff[1])
  tmp.replace(path);record=dict(PrimeIndex=pi,Prime=ps[pi],K=K1,Rank=rank,SHA256=digest(path),Signature=sig)
  save(path.with_suffix('.json'),record);records.append(record)
  report('prime-back-map-complete',**{k:v for k,v in record.items() if k!='K'})
  del Vs,coeff
 ward_rank=sum(i<2*ward_count for i in piv)
 result=dict(Signature=sig,Rank=rank,WardSpanRank=ward_rank,IdentityIndependentOfFormalWardSpan=2*identity_index in piv,
             Pivots=piv,K=rank+64,VerifiedPrimes=records,FiniteNormAdmissionPending=True,
             ExactRankProven=False,RationalReconstructionComplete=False,WardConstraintsApplied=False,
             Scope='modular rank and complete symbolic back-map, using frozen public routines')
 save(S/'modular-rank.json',result)
 save(S/'projection-extension-request.json',dict(Reason='public-CRT-first-batch',KRequired=rank+64,
      PrimesRequired=[3,4,5,6],ExistingPrimes=[0,1,2],HeldOutPrimeIndex=6,Signature=sig))
 report('modular-rank-and-back-map-complete',Rank=rank,WardSpanRank=ward_rank,
        Next='additional four prime projections, then CRT with held-out verification',WardConstraintsApplied=False)
if __name__=='__main__':
 try:main()
 except Exception:
  error=traceback.format_exc();save(S/'failure.json',dict(JobID=JOB,Error=error));report('failed',Error=error);raise
