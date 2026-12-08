"""Refine a saved certificate, then check every original equation and PSD block.

SVD is only a correction preconditioner. It does not replace the acceptance
equations or alter the feasible set. All pre-refinement files are retained.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('OMP_NUM_THREADS','2')
import argparse, hashlib, json, shutil, sys, time
from pathlib import Path
sys.path[:0]=[r'D:\CodexRuns\bfss-level8-static\python-mosek11']
import numpy as np
from scipy import sparse, linalg
ROOT=Path(__file__).resolve().parent

def read(path):
 return json.loads(path.read_text(encoding='utf-8-sig'))

def affine(d):
 p=np.asarray(d['positions'],int).reshape(-1,2)-1
 return sparse.csr_matrix((d['values'],(p[:,0],p[:,1])),shape=d['shape']),np.asarray(d['constant'])

def main():
 started=time.time()
 ap=argparse.ArgumentParser();ap.add_argument('--key',required=True);args=ap.parse_args()
 key=args.key;result_path=ROOT/(key+'-result.json');certificate=ROOT/(key+'-certificate.npz')
 row=read(result_path)
 if 'Bound' not in row or not certificate.exists():return 2
 part=row['Component'];t=row['Time'];sign=row['Sign']
 data=read(ROOT/f'numeric-L8-{part}-sign{sign}.json')
 parts=[affine(data[k]) for k in ['eqbase','eqsign','eqtime']]
 A=parts[0][0]+parts[1][0]+t*parts[2][0];c=parts[0][1]+parts[1][1]+t*parts[2][1]
 x=np.load(certificate)['values'];original=x.copy()
 before=float(np.max(abs(A@x+c)))
 digest=hashlib.sha256(certificate.read_bytes()).hexdigest()
 archive=ROOT/'attempts'/key/('before-refinement-'+digest[:12]);archive.mkdir(parents=True,exist_ok=True)
 for suffix in ['-result.json','-certificate.npz','-original-identity.npz','-independent-wl-audit.json']:
  path=ROOT/(key+suffix)
  if path.exists() and not (archive/path.name).exists():shutil.copy2(path,archive/path.name)
 lift=sparse.load_npz(ROOT/f'terminal-lift-{part}.npz')
 nf=np.load(ROOT/'nested-affine-reduction.npz')['projection'].shape[1];first=A.shape[0]-nf-1
 dense=(A[first:]@lift).toarray()
 u,s,vh=linalg.svd(dense,full_matrices=False);rank=int(np.sum(s>max(1.,s[0])*1e-14))
 best=x.copy();best_res=before;history=[before]
 for _ in range(5):
  residual=A@x+c
  x-=lift@(vh[:rank].T@((u[:,:rank].T@residual[first:])/s[:rank]))
  res=float(np.max(abs(A@x+c)));history.append(res)
  if np.isfinite(res) and res<best_res:best=x.copy();best_res=res
 x=best;eigs=[]
 for block in data['blocks']:
  d=block['dimension'];B,b=affine(block['base']);I,ic=affine(block['inverse']);i,j=np.tril_indices(d)
  mat=np.zeros((d,d));mat[i,j]=(B+I/t)@x+b+ic/t;mat[j,i]=mat[i,j]
  eigs.append(float(linalg.eigvalsh(mat)[0]))
 violation=max(0.,-min(eigs));passed=bool(np.isfinite(x).all() and best_res<=1e-8 and violation<1e-7)
 row.update(OriginalEqualityResidual=best_res,MaximumPSDViolation=violation,OriginalMinimumEigenvalues=eigs,
  Bound=float(sign*x[data['ell']-1]/9),Passed=passed,OptimizationQualified=False,
  EqualityRefinement=dict(OriginalResidual=before,ResidualHistory=history,MaximumCoordinateCorrection=float(np.max(abs(x-original))),
   CorrectionPreconditionerRank=rank,AllOriginalEqualityRowsChecked=A.shape[0],AllOriginalPSDConesChecked=len(eigs),
   ConstraintsRemoved=0,InputCertificateSHA256=digest,Seconds=time.time()-started))
 # Any old identity or symbolic audit belongs to the old vector and must rerun.
 for name in ['OriginalStaticIdentityPassed','OriginalStaticIdentityCoefficientResidual','CertificateSHA256']:
  row.pop(name,None)
 temp=certificate.with_suffix('.tmp.npz');np.savez_compressed(temp,values=x);temp.replace(certificate)
 row['CertificateSHA256']=hashlib.sha256(certificate.read_bytes()).hexdigest()
 temp=result_path.with_suffix('.json.tmp');temp.write_text(json.dumps(row,indent=2));temp.replace(result_path)
 print('REFINED',json.dumps({k:row[k] for k in ['Key','Passed','Bound','OriginalEqualityResidual','MaximumPSDViolation','EqualityRefinement']}),flush=True)
 return 0 if passed else 2

if __name__=='__main__':
    result=main()
    if result==2:
        key=sys.argv[sys.argv.index('--key')+1]
        row=read(ROOT/(key+'-result.json'))
        sys.path.insert(0,str(ROOT.parent))
        from repair_cones import repair
        repair(row['Time'],row['Component'],row['Sign'])
        stage=ROOT/'cone-repair'/key
        repaired=read(stage/(key+'-result.json'))
        if repaired['Passed']:
            for suffix in ['-result.json','-certificate.npz']:
                shutil.copyfile(stage/(key+suffix),ROOT/(key+suffix))
            result=0
    raise SystemExit(result)
