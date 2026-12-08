"""Run sealed SDPB input and preserve candidates for original-coordinate audits."""
import argparse
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import time
from decimal import Decimal, getcontext
from pathlib import Path

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser();parser.add_argument('direction',choices=['lower','upper']);parser.add_argument('--ranks',type=int,default=28);parser.add_argument('--precision',type=int,default=1024);parser.add_argument('--launcher',choices=['local','slurm'],default='local');parser.add_argument('--nodes',type=int,default=1);parser.add_argument('--attempt');parser.add_argument('--initial-primal');parser.add_argument('--initial-dual');parser.add_argument('--initial-checkpoint');parser.add_argument('--threshold',default='1e-30');parser.add_argument('--case',required=True)
parser.add_argument('--step-reduction')
parser.add_argument('--gap-threshold',default='1e-9')
args=parser.parse_args();getcontext().prec=max(390,(args.precision*30103+99999)//100000+80)
assert args.initial_checkpoint and args.attempt.startswith('physical-gap-')
gap_threshold=Decimal(args.gap_threshold);assert gap_threshold.is_finite() and 0<gap_threshold<=Decimal('1e-9')
assert re.fullmatch('[a-z0-9_-]+',args.case)
model=root/'next/sdp-cases'/args.case;seal=json.loads((model/'result.json').read_text())
assert seal['Passed'] and seal['ReadyForSDPB'] and seal['AllCommonEliminationIdentitiesVerifiedExactly'] and seal['AllGramCommonKernelsVerifiedExactly']
X2_PAIR=seal['X2ExactRational'];assert X2_PAIR in [[9,25],[19,50],[39,100],[73,200],[37,100],[2,5],[29,80],[3,8],[41,100],[21,50]] and not seal['PointwiseEliminationPerformed']
assert seal['X2ExactRational']==X2_PAIR and args.precision>=1024
sdpa=seal.get('InputFormat')=='SDPA sparse';input_key='SDPA' if sdpa else 'PMP'
source=Path(seal[input_key][args.direction]['Path']);h=hashlib.sha256()
with source.open('rb') as stream:
    for block in iter(lambda:stream.read(1048576),b''):h.update(block)
assert h.hexdigest()==seal[input_key][args.direction]['SHA256']
nearby_seed_proof=None
seedpath=root/'reduction/nearby-primal-seed/result.json'
if not args.attempt and not args.initial_checkpoint and args.case=='phase-folded-scaled-model' and seedpath.exists():
    seed=json.loads(seedpath.read_text());assert seed['Passed']
    if seed['SeedAccepted']:
        assert seed['FixedX2ExactRational']==X2_PAIR and seed['ModelSealSHA256']==hashlib.sha256((model/'result.json').read_bytes()).hexdigest()
        state=seed['States'][args.direction];initial=Path(state['Path']);assert len(state['Files'])==57
        for name,sha in state['Files'].items():
            assert Path(name).name==name and hashlib.sha256((initial/name).read_bytes()).hexdigest()==sha
        args.initial_checkpoint=str(initial);nearby_seed_proof=hashlib.sha256(seedpath.read_bytes()).hexdigest()
if args.attempt:assert re.fullmatch('[a-z0-9_-]+',args.attempt)
work=root/'next/sdp-runs'/args.case/(args.attempt or 'initial')/args.direction
work.mkdir(parents=True,exist_ok=True)
assert not (work/'out').exists(),'preserve previous run and use a new output directory for retries'
image=root.parent/'SU2-public-repro-20261119/software/sdpb_official.sif'
prefix=['singularity','exec','--cleanenv','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1','--bind',str(root)+':'+str(root),str(image),'mpirun','--oversubscribe','--bind-to','none']
def save(value):
    payload=dict(Time=time.time(),Direction=args.direction);payload.update(value)
    target=work/'status.json';tmp=target.with_suffix('.tmp');tmp.write_text(json.dumps(payload,indent=2));tmp.replace(target)
def run(name,np,command):
    start=time.time()
    if args.launcher=='slurm':
        nodes=min(args.nodes,np);assert np%nodes==0
        os.environ.update(PMIX_MCA_psec='native',PMIX_MCA_gds='hash',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
        cmd=['/rmprog/slurm/v22.05.7/bin/srun','--mpi=pmix_v3','--nodes='+str(nodes),'--ntasks='+str(np),'--ntasks-per-node='+str(np//nodes),'--cpus-per-task=1','--cpu-bind=cores','env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD','singularity','exec','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1','--bind',str(root)+':'+str(root),str(image)]+command
    else:cmd=prefix+['-np',str(np)]+command
    (work/(name+'-command.json')).write_text(json.dumps(cmd))
    with (work/(name+'.log')).open('w') as log:
        process=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        latest=None
        while True:
            try:code=process.wait(timeout=30);break
            except subprocess.TimeoutExpired:
                path=work/'out/iterations.json'
                if path.exists():
                    text=path.read_text().rstrip().rstrip(',]')
                    try:latest=json.loads(text[text.rindex('{'):])
                    except (ValueError,KeyError):pass
                save(dict(Stage=name,MPIRanks=np,Seconds=time.time()-start,LastIteration=latest))
    if code:raise RuntimeError('{} exited {}; inspect its saved log'.format(name,code))
    return time.time()-start
try:
    preprocessing=0.0
    if not sdpa:
        save(dict(Stage='pmp2sdp',MPIRanks=1))
        preprocessing=run('pmp2sdp',1,['pmp2sdp','--input',str(source),'--output',str(work/'sdp'),'--precision',str(args.precision)])
    initial=[]
    for key,value in [('initialMatrixScalePrimal',args.initial_primal),('initialMatrixScaleDual',args.initial_dual)]:
        if value is not None:
            scalar=Decimal(value);assert scalar.is_finite() and scalar>0;initial.extend(['--'+key,value])
    if args.step_reduction is not None:
        scalar=Decimal(args.step_reduction);assert scalar.is_finite() and 0<scalar<1;initial.extend(['--stepLengthReduction',args.step_reduction])
    if args.initial_checkpoint:
        checkpoint=Path(args.initial_checkpoint).resolve();assert os.path.commonpath([str(root),str(checkpoint)])==str(root) and checkpoint.is_dir();initial.extend(['--initialCheckpointDir',str(checkpoint)])
    threshold=Decimal(args.threshold);assert threshold.is_finite() and 0<threshold<=Decimal('1e-30')
    solve=run('sdpb',args.ranks,['sdpb','--sdpDir',str(source if sdpa else work/'sdp'),'--outDir',str(work/'out'),'--checkpointDir',str(work/'checkpoint'),'--precision',str(args.precision),'--maxIterations','1000','--dualityGapThreshold',args.gap_threshold,'--primalErrorThreshold',args.threshold,'--dualErrorThreshold',args.threshold,'--writeSolution','x,X,Y' if sdpa else 'x,y,X','--noFinalCheckpoint']+initial)
    text=(work/'out/out.txt').read_text();values={k:Decimal(v) for k,v in re.findall(r'(primalObjective|dualObjective|dualityGap|primalError|dualError)\s*=\s*([^;\s]+)',text)}
    termination=re.search(r'terminateReason\s*=\s*"([^"]+)"',text).group(1)
    coefficients=json.loads((model/'coordinate-and-objective.json').read_text());y=(work/('out/x.txt' if sdpa else 'out/y.txt')).read_text().split();n=int(y[0]);assert int(y[1])==1 and n==len(coefficients['OriginalFreeCoordinateIndices']) and len(y)==n+2
    free_powers=seal.get('FreeCoordinateScalePowerTwo',[0]*n);assert len(free_powers)==n
    native_y=[str(Decimal(a)*(Decimal(2)**int(e))) for a,e in zip(y[2:],free_powers)]
    (work/'free-original-coordinates.json').write_text(json.dumps(dict(Indices=coefficients['OriginalFreeCoordinateIndices'],Values=native_y,Direction=args.direction,PrecisionBits=args.precision),separators=(',',':')))
    sign=(1 if args.direction=='lower' else -1) if sdpa else (-1 if args.direction=='lower' else 1)
    bound=values['dualObjective' if sdpa else 'primalObjective'];feasible=values['primalObjective' if sdpa else 'dualObjective']
    scale_power=int(seal.get('ObjectiveScaleExactPowerTwo',0));objective_scale=Decimal(2)**scale_power
    result=dict(SolverExitedSuccessfully=True,Direction=args.direction,Termination=termination,BoundCandidate=str(sign*bound/objective_scale),FeasiblePointObjectiveCandidate=str(sign*feasible/objective_scale),Metrics={k:str(v) for k,v in values.items()},ObjectiveScaleExactPowerTwo=scale_power,PhysicalDualError=str(values['dualError']/objective_scale),PhysicalAbsoluteGap=str(abs(values['primalObjective']-values['dualObjective'])/objective_scale),PrecisionBits=args.precision,MPIRanks=args.ranks,InputFormat=input_key,InputSHA256=h.hexdigest(),ModelRoot=str(model),FreeCoordinateFile='x.txt' if sdpa else 'y.txt',DualPSDFilePrefix='Y_matrix_' if sdpa else 'X_matrix_',SourceGenerationFilesAudited=169990,FixedX2ExactRational=X2_PAIR,OriginalCoordinateAuditPassed=False,BoundCertified=False,RequiredOriginalPrimalDualThreshold='1e-7',Seconds=dict(Preprocessing=preprocessing,Solve=solve))
    result.update(PhysicalGapThreshold=args.gap_threshold,PhysicalResidualThreshold=args.threshold,OriginalAuditThresholdUnchanged=True)
    result.update(Case=args.case,IsOuterRelaxation=seal['IsOuterRelaxation'],AllOriginalProductIdentitiesEnforced=seal['AllOriginalProductIdentitiesEnforced'],FixedKExactRational=seal['FixedKExactRational'])
    if nearby_seed_proof:result['VerifiedNearbyPrimalSeedSHA256']=nearby_seed_proof
    if 'FreeCoordinateScalePowerTwo' in seal:
        result['PhysicalDualError']=str(values['dualError']/objective_scale/(Decimal(2)**min(free_powers)));result['PhysicalDualErrorIsConservativeBound']=True;result['NumericalReparametrizationInverted']=True
    spec=importlib.util.spec_from_file_location('physical_guard',root/'audit-physical-sdpa-state.py');guard=importlib.util.module_from_spec(spec);spec.loader.exec_module(guard)
    physical=guard.check(model,work);result.update(PhysicalStateAuditPassed=physical['Passed'],PhysicalStateAudit=physical)
    if physical['Passed']:
        (work/'candidate-result.json').write_text(json.dumps(result,indent=2));save(dict(Stage='awaiting-original-coordinate-primal-dual-audit',**result))
    else:
        (work/'refinement-required.json').write_text(json.dumps(result,indent=2));save(dict(Stage='physical-refinement-required',**result))
    print(json.dumps(result),flush=True)
except BaseException as error:
    save(dict(Stage='failed',ErrorType=type(error).__name__,Error=str(error)[:1800]));raise
