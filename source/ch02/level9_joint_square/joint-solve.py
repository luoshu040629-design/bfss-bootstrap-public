"""SDPB joint xmin run; all output is provisional until independent audits."""
import argparse,hashlib,json,os,re,subprocess,time
from decimal import Decimal,getcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parent;MODEL=ROOT/'model';getcontext().prec=390
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
p=argparse.ArgumentParser();p.add_argument('--attempt',default='xmin');p.add_argument('--initial');p.add_argument('--threshold',default='1e-50');p.add_argument('--iterations',type=int,default=1200);a=p.parse_args();assert re.fullmatch('[a-z0-9_-]+',a.attempt)
work=ROOT/'solves'/a.attempt;work.mkdir(parents=True,exist_ok=True);assert not (work/'out').exists();seal=read(MODEL/'result.json');assert seal['Passed'] and seal['ReadyForSDPB'] and seal['AllOriginalEqualitiesVerifiedExactly'];source=Path(seal['SDPA']['Path']);assert sha(source)==seal['SDPA']['SHA256'];image=ROOT.parent/'SU2-public-repro-20261119/software/sdpb_official.sif'
if not a.initial and (MODEL/'seed-result.json').exists():
    seed=read(MODEL/'seed-result.json');assert seed['Passed'] and seed['ModelSealSHA256']==sha(MODEL/'result.json')
    for name,digest in seed['Files'].items():assert sha(MODEL/'initial'/name)==digest
    a.initial=str(MODEL/'initial')
def save(d):
    q=work/'status.tmp';q.write_text(json.dumps(dict(Time=time.time(),Attempt=a.attempt,**d),indent=2));q.replace(work/'status.json')
os.environ.update(PMIX_MCA_psec='native',PMIX_MCA_gds='hash',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
cmd=['/rmprog/slurm/v22.05.7/bin/srun','--mpi=pmix_v3','--nodes=2','--ntasks=56','--ntasks-per-node=28','--cpus-per-task=1','--cpu-bind=cores','env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD','singularity','exec','--env','OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1','--bind',str(ROOT)+':'+str(ROOT),str(image),'sdpb','--sdpDir',str(source),'--outDir',str(work/'out'),'--checkpointDir',str(work/'checkpoint'),'--precision','1024','--maxIterations',str(a.iterations),'--dualityGapThreshold',a.threshold,'--primalErrorThreshold',a.threshold,'--dualErrorThreshold',a.threshold,'--writeSolution','x,X,Y','--noFinalCheckpoint','--stepLengthReduction','0.7']
if a.initial:cmd+=['--initialCheckpointDir',a.initial]
else:cmd+=['--initialMatrixScalePrimal','1000000','--initialMatrixScaleDual','2.11758236813575084767080625169910490512847900390625e-28']
(work/'command.json').write_text(json.dumps(cmd));began=time.time();save(dict(Stage='starting',MPIRanks=56))
try:
    with (work/'sdpb.log').open('w') as f:
        process=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT)
        while True:
            try:code=process.wait(timeout=30);break
            except subprocess.TimeoutExpired:
                latest=None;path=work/'out/iterations.json'
                if path.exists():
                    text=path.read_text().rstrip().rstrip(',]')
                    try:latest=json.loads(text[text.rindex('{'):])
                    except (ValueError,KeyError):pass
                save(dict(Stage='sdpb',MPIRanks=56,Seconds=time.time()-began,LastIteration=latest))
    assert code==0,('SDPB exit',code)
    text=(work/'out/out.txt').read_text();values={k:Decimal(v) for k,v in re.findall(r'(primalObjective|dualObjective|dualityGap|primalError|dualError)\s*=\s*([^;\s]+)',text)};termination=re.search(r'terminateReason\s*=\s*"([^"]+)"',text).group(1);scale=Decimal(2)**seal['ObjectiveScaleExactPowerTwo']
    coordinates=read(MODEL/'coordinates.json');free=coordinates['OriginalFreeCoordinateIndices'];raw=(work/'out/x.txt').read_text().split();assert int(raw[0])==len(free) and int(raw[1])==1 and len(raw)==len(free)+2;y=dict(zip(free,map(Decimal,raw[2:])));y[0]=Decimal(1)
    def evaluate(terms):return sum((sum(Decimal(n)/Decimal(q)*Decimal(d).sqrt() for d,n,q in v))*y[j] for j,v in terms)
    xv=evaluate(coordinates['Objectives']['x']);kv=evaluate(coordinates['Objectives']['K']);sv=evaluate(coordinates['Observables'][str(coordinates['Square'])]);products=[];original_map=dict(coordinates['OriginalToCompact'])
    for original,product in coordinates['Products']:
        moment=evaluate(coordinates['Observables'][str(original_map[original])]);lifted=evaluate(coordinates['Observables'][str(product)]);products.append(dict(OriginalCoordinate=original,Moment=str(moment),LiftedProduct=str(lifted),Gap=str(lifted-xv*moment)))
    result=dict(SolverExitedSuccessfully=True,Termination=termination,X2Candidate=str(xv),KCandidate=str(kv),SquareMoment=str(sv),SquareGap=str(sv-xv*xv),ProductGaps=products,RelaxedX2DualBoundCandidate=str(values['dualObjective']/scale),RelaxedX2PrimalCandidate=str(values['primalObjective']/scale),PhysicalAbsoluteGap=str(abs(values['primalObjective']-values['dualObjective'])/scale),Metrics={k:str(v) for k,v in values.items()},ObjectiveScaleExactPowerTwo=seal['ObjectiveScaleExactPowerTwo'],PrecisionBits=1024,MPIRanks=56,Seconds=time.time()-began,InputSHA256=sha(source),AllIndependentAuditsPassed=False,PhysicalCurveClosureProved=False)
    result.update(ObjectiveType=seal.get('ObjectiveType','xmin'),ObjectivePrimalCandidate=str(values['primalObjective']/scale),ObjectiveDualCandidate=str(values['dualObjective']/scale))
    if result['ObjectiveType']!='xmin':
        result.pop('RelaxedX2DualBoundCandidate');result.pop('RelaxedX2PrimalCandidate')
    (work/'candidate-result.json').write_text(json.dumps(result,indent=2));(work/'free-coordinates.json').write_text(json.dumps(dict(Indices=free,Values=raw[2:])));save(dict(Stage='awaiting-independent-audit',**result));print(json.dumps(result),flush=True)
except BaseException as error:save(dict(Stage='failed',Error=str(error),Seconds=time.time()-began));raise
