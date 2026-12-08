"""Compile the streaming converter and solve two analytically known K minima."""
import gzip,hashlib,json,os,re,shutil,subprocess,time,traceback
from pathlib import Path
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a');F=R/'finite-norm-sdp-20261204';U=F/'finite-form-strictness-v2';H=Path('/home/yangzhenb/bfss-su3-recovery-20261203/finite-norm-sdp-20261204');L=U/'k-minmax-seven-v1';root=L/'minmax-converter-validation-v1';root.mkdir(exist_ok=True);B='/rmprog/slurm/v22.05.7/bin/'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,d):
 t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,indent=2));t.replace(p)
def run(a,timeout=300):
 p=subprocess.run(a,stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,timeout=timeout);assert p.returncode==0,(a,p.stderr[-3000:]);return p.stdout
try:
 (L/'bin').mkdir(exist_ok=True);exe=L/'bin/assemble-kmm7-input-v1';source=H/'assemble_kmm7_input_v1.cpp';assert sha(source)==os.environ['KMM7_CONVERTER_SOURCE_SHA'];run([shutil.which('g++'),'-O3','-std=c++11',str(source),'-lz','-o',str(exe)]);runtime=json.loads((F/'runtime-sandbox-v1.json').read_text());results=[]
 for case,bound,split in [('full-no-artificial-cap',2,False),('reused-variables-point-constants',3,True)]:
  folder=root/case;folder.mkdir(exist_ok=True);seed=folder/'seed';seed.mkdir(exist_ok=True);header=folder/'header.gz';variables=folder/'old-variables.gz';constants=folder/'new-constants.gz';artificial=folder/'excluded-artificial-cap.gz'
  for path,text in [(header,'* sdpb.objectiveConst 0\n1\n1\n1\n1\n'),(variables,'0 1 1 1 2\n1 1 1 1 1\n2 1 1 1 -1\n'),(constants,'0 1 1 1 3\n'),(artificial,'0 2 1 1 -1\n1 2 1 1 -1\n')]:
   with gzip.open(path,'wt') as s:s.write(text)
  output=folder/'input.dat-s.gz';converted=json.loads(run([str(exe),str(output),str(header),'1','1',str(variables),str(constants) if split else '-']));assert converted['Passed'] and converted['RemovedTauRecords']==1 and converted['Variables']==converted['Blocks']==1
  with gzip.open(output,'rt') as s:lines=s.read().splitlines();assert lines[:5]==['* sdpb.objectiveConst 0','1','1','1','1'];assert sorted(lines[5:])==sorted(['1 1 1 1 1','0 1 1 1 '+str(bound)])
  (seed/'x.txt').write_text('1 1\n'+str(bound+1)+'\n');(seed/'X_matrix_0.txt').write_text('1 1\n1\n');(seed/'Y_matrix_0.txt').write_text('1 1\n1\n');(seed/'block_timings').write_text('1\n')
  args=[B+'srun','--mpi=pmix_v3','--nodes=1','--ntasks=1','--cpu-bind=cores','env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD',shutil.which('singularity'),'exec','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1','--bind',str(R)+':'+str(R),runtime['Path'],'sdpb','--sdpDir',str(output),'--outDir',str(folder/'out'),'--checkpointDir',str(folder/'checkpoint'),'--initialCheckpointDir',str(seed),'--precision','512','--maxIterations','40','--dualityGapThreshold','1e-12','--primalErrorThreshold','1e-60','--dualErrorThreshold','1e-60','--maxMemory','2G','--maxSharedMemory','1G','--verbosity','2','--stepLengthReduction','.7'];native=run(args,600);(folder/'native.stdout').write_text(native);assert re.search(r'precision\(actual\)\s*=\s*512\s*\(512\)',native)
  raw=(folder/'out/iterations.json').read_text();rows=[];decoder=json.JSONDecoder()
  for m in re.finditer(r'\{',raw):
   try:
    row,_=decoder.raw_decode(raw[m.start():])
    if isinstance(row,dict) and 'iteration' in row:rows.append(row)
   except ValueError:pass
  last=rows[-1];assert abs(float(rows[0]['P-obj'])-(bound+1))<1e-10 and abs(float(rows[0]['D-obj'])-bound)<1e-80;assert abs(float(last['P-obj'])-bound)<1e-8 and abs(float(last['D-obj'])-bound)<1e-80;assert max(float(last['P-err']),float(last['D-err']))<1e-80
  results.append(dict(Case=case,ExpectedMinimum=bound,ObservedPrimal=float(last['P-obj']),ObservedDual=float(last['D-obj']),Iterations=len(rows),PrimalDualSignsVerified=True,ArtificialCapRemoved=True,TauRemoved=True,Passed=True))
 folder=root/'maximize-K';folder.mkdir(exist_ok=True);seed=folder/'seed';seed.mkdir(exist_ok=True);header=folder/'header.gz';first=folder/'block1.gz';second=folder/'block2.gz'
 for path,text in [(header,'* sdpb.objectiveConst 0\n1\n2\n1 1\n-1\n'),(first,'0 1 1 1 2\n1 1 1 1 1\n2 1 1 1 -1\n'),(second,'0 2 1 1 -4\n1 2 1 1 -1\n2 2 1 1 -1\n')]:
  with gzip.open(path,'wt') as s:s.write(text)
 output=folder/'input.dat-s.gz';converted=json.loads(run([str(exe),str(output),str(header),'1','1',str(first),'-','2','1',str(second),'-']));assert converted['Passed'] and converted['KObjectiveSign']==-1 and converted['RemovedTauRecords']==2
 (seed/'x.txt').write_text('1 1\n3\n');(seed/'block_timings').write_text('1\n1\n')
 for b,y in [(0,1),(1,2)]:
  (seed/('X_matrix_%d.txt'%b)).write_text('1 1\n1\n');(seed/('Y_matrix_%d.txt'%b)).write_text('1 1\n'+str(y)+'\n')
 args=[B+'srun','--mpi=pmix_v3','--nodes=1','--ntasks=1','--cpu-bind=cores','env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD',shutil.which('singularity'),'exec','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1','--bind',str(R)+':'+str(R),runtime['Path'],'sdpb','--sdpDir',str(output),'--outDir',str(folder/'out'),'--checkpointDir',str(folder/'checkpoint'),'--initialCheckpointDir',str(seed),'--precision','512','--maxIterations','50','--dualityGapThreshold','1e-12','--primalErrorThreshold','1e-60','--dualErrorThreshold','1e-60','--maxMemory','2G','--maxSharedMemory','1G','--verbosity','2','--stepLengthReduction','.7'];native=run(args,600);(folder/'native.stdout').write_text(native);raw=(folder/'out/iterations.json').read_text();rows=[];decoder=json.JSONDecoder()
 for m in re.finditer(r'\{',raw):
  try:
   row,_=decoder.raw_decode(raw[m.start():])
   if isinstance(row,dict) and 'iteration' in row:rows.append(row)
  except ValueError:pass
 last=rows[-1];assert abs(float(rows[0]['P-obj'])+3)<1e-10 and abs(float(rows[0]['D-obj'])+6)<1e-80;assert abs(float(last['P-obj'])+4)<1e-8 and abs(float(last['D-obj'])+4)<1e-8;assert max(float(last['P-err']),float(last['D-err']))<1e-80
 results.append(dict(Case='maximize-K-via-negative-objective',ExpectedMaximum=4,PhysicalPrimal=-float(last['P-obj']),PhysicalDualUpper=-float(last['D-obj']),ObjectiveSign=-1,Passed=True))
 result=dict(Passed=True,Cases=results,Executable=str(exe),ExecutableSHA256=sha(exe),SourceSHA256=sha(source),NativeSolverSHA256=runtime['SolverSHA256'],PrecisionBits=512);save(root/'result.json',result);print(json.dumps(result),flush=True)
except BaseException:save(root/'error.json',dict(Error=traceback.format_exc()));raise
