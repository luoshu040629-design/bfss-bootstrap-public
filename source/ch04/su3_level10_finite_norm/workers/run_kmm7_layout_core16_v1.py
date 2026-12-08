"""One Newton step from a known primal/dual interior point checks a new layout."""
import hashlib,json,os,shutil,time
from pathlib import Path
from flint import arb,ctx,fmpq
ctx.prec=1024
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a');F=R/'finite-norm-sdp-20261204';U=F/'finite-form-strictness-v2';folder=U/'k-minmax-seven-v1/core16-layout-348-v1';folder.mkdir(exist_ok=True);rank=int(os.environ['SLURM_PROCID']);tasks=int(os.environ['SLURM_NTASKS']);nodes=int(os.environ['SLURM_NNODES']);assert tasks==16*nodes
orders=json.loads((U/'k-minmax-seven-v1/x0450/min-input.json').read_text())['Orders'];assert len(orders)==348;seed=folder/'seed'
def dec(q):return arb(q).str(200,radius=False)
if rank==0:
 seed.mkdir(exist_ok=True);positive=sum(n for b,n in enumerate(orders) if b%2==0);negative=sum(n for b,n in enumerate(orders) if b%2);data=['* sdpb.objectiveConst 0','1','348',' '.join(map(str,orders)),'1']
 for b,n in enumerate(orders):
  sign=1 if b%2==0 else -1;bound=fmpq(1000000-b if sign==1 else 3000000+b,1000000);xdiag=sign*(2-bound);y=fmpq(2,positive) if sign==1 else fmpq(1,negative);assert xdiag>0 and y>0
  for i in range(1,n+1):data.extend(['0 %d %d %d %s'%(b+1,i,i,dec(sign*bound)),'1 %d %d %d %d'%(b+1,i,i,sign)])
  for key,value in [('X',xdiag),('Y',y)]:
   with (seed/('%s_matrix_%d.txt'%(key,b))).open('w') as stream:
    stream.write('%d %d\n'%(n,n))
    for i in range(n):stream.write(' '.join(dec(value) if i==j else '0' for j in range(n))+'\n')
 (seed/'x.txt').write_text('1 1\n2\n');(seed/'block_timings').write_text('\n'.join(str(n*n) for n in orders)+'\n');(folder/'input.dat-s').write_text('\n'.join(data)+'\n')
 meta=dict(JobID=os.environ['SLURM_JOB_ID'],StepID=os.environ['SLURM_STEP_ID'],Nodes=nodes,Ranks=tasks,RanksPerNode=16,Orders=orders,InitialX='2',KnownPrimalDualInterior=True,InputSHA256=hashlib.sha256((folder/'input.dat-s').read_bytes()).hexdigest());tmp=folder/'ready.tmp';tmp.write_text(json.dumps(meta));tmp.replace(folder/'ready.json')
else:
 deadline=time.monotonic()+180
 while not (folder/'ready.json').exists():assert time.monotonic()<deadline;time.sleep(.1)
runtime=json.loads((F/'runtime-sandbox-v1.json').read_text());assert runtime['Passed'] and runtime['SameSolverBinary']
options=['sdpb','--sdpDir',str(folder/'input.dat-s'),'--outDir',str(folder/'out'),'--checkpointDir',str(folder/'checkpoint'),'--initialCheckpointDir',str(seed),'--precision','512','--maxIterations','1','--dualityGapThreshold','1e-40','--primalErrorThreshold','1e-40','--dualErrorThreshold','1e-40','--initialMatrixScalePrimal','1','--initialMatrixScaleDual','1','--maxMemory','8G','--maxSharedMemory','4G','--procGranularity','16','--verbosity','2','--writeSolution','x,X,Y','--stepLengthReduction','.7','--noFinalCheckpoint']
command=['env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD',shutil.which('singularity'),'exec','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,OMPI_MCA_btl_tcp_if_include=12.0.0.0/8,OMPI_MCA_oob_tcp_if_include=12.0.0.0/8','--bind',str(R)+':'+str(R),runtime['Path']]+options;os.execvp(command[0],command)
