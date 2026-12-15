"""Read exact legacy X*psi^6 coefficient streams on the shared slice probes."""
import json,multiprocessing,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic();CORE=None;METAS=None;WHERE=None
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def evaluate(j):
 meta=METAS[j];catalog=[CORE.Q.parse(q) for q in meta['Catalog']];values={}
 for fs,k in CORE.terms(meta,verify=True):
  i=WHERE.get(fs)
  if i is not None:
   assert i not in values,'A compact polynomial coefficient was stored twice'
   if any(catalog[k]):values[i]=CORE.Q.serial(catalog[k])
 save('operator-'+str(j).zfill(3)+'.json',dict(Passed=True,Operator=j,Values=sorted(values.items()),
    BinarySHA256=meta['BinarySHA256'],OriginalOperatorSHA256=meta['OriginalOperatorSHA256'],
    AllOriginalAuxiliaryCoefficientsRoundtripped=meta['AllOriginalAuxiliaryCoefficientsRoundtripped']))
 return j
def main():
 global CORE,METAS,WHERE
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_aux_slice_plan import plan
 CORE,METAS,basis,info=plan(R,H);WHERE={tuple(fs):i for i,fs in enumerate(info['Probes'])}
 save('work-plan.json',info)
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);done=[]
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for j in pool.imap_unordered(evaluate,range(len(METAS)),chunksize=1):
   done.append(j);save('progress.json',dict(Stage='reading-existing-auxiliary-coupling-coefficients',
      Completed=len(done),Total=98,Workers=workers,Seconds=time.monotonic()-START))
 save('result.json',dict(Passed=True,Completed=sorted(done),Total=98,TotalProbes=len(info['Probes']),
    InputFingerprint=info['Fingerprint'],AllLegacyBinaryHashesVerified=True,
    OldExactSpanProofSHA256=info['OldExactSpanProofSHA256'],OldAdmittedCouplingsEmbedded=False,
    JointAuxiliaryEliminationComplete=False,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
