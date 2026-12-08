"""Numerical diagnostic of the retained formal hierarchy; no physical certification."""
import datetime,gzip,hashlib,json,math,os,pickle,re,shutil,subprocess,traceback
from fractions import Fraction as F
from pathlib import Path
C=json.loads(Path(os.environ['SU3_KBOUND_CONFIG']).read_text());D=Path(C['Directory']);JOB=os.environ['SLURM_JOB_ID']
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def save(name,v):
    p=D/name;t=p.with_suffix('.tmp');t.write_text(json.dumps(v,indent=2));t.replace(p)
def report(phase,**extra):
    v=dict(JobID=JOB,Time=datetime.datetime.now().isoformat(),Phase=phase,
        ConditionalOnFormalWardSystem=True,PhysicalCertificate=False,**extra)
    save('progress.json',v);print(json.dumps(v),flush=True)
def command(np_,executable,args,log):
    base=['singularity','exec','--bind',str(D)+':/work','--pwd','/work','--cleanenv','--env','OMP_NUM_THREADS=1','--env','OPENBLAS_NUM_THREADS=1',
        '--env','MKL_NUM_THREADS=1','--env','OMPI_MCA_osc=sm,pt2pt','--env','OMPI_MCA_btl=self,tcp',C['Image'],
        'mpirun','--mca','osc','sm,pt2pt','--mca','btl','self,tcp','--oversubscribe','--bind-to','none','-np',str(np_),executable]
    args=[('/work'+a[len(str(D)):]) if a==str(D) or a.startswith(str(D)+'/') else a for a in args]
    with (D/log).open('a') as f:r=subprocess.run(base+args,stdout=f,stderr=subprocess.STDOUT,cwd=D)
    return r.returncode
def main():
    report('verifying-conditional-input')
    for p,sha in C['SourcePins'].items():assert digest(p)==sha
    assert digest(C['InputArtifact'])==C['InputSHA256']
    with gzip.open(C['InputArtifact'],'rb') as f:p=pickle.load(f)
    assert p['Schema']=='SU3-formal-facial-reduced-pencil-v1' and len(p['Blocks'])==146
    assert p['WardEliminationProof']['AllWardRowsVanishExactly'] and p['CommonKernelReductionApplied']
    assert p['DomainAdmissionPending'] and not p['SDPReady']
    assert shutil.disk_usage(D).free>=8*1024**3
    from su3_full_20261121.vendor.bfss.problem import Problem,Block
    from su3_full_20261121.vendor.bfss import sdp
    import mpmath as mp
    mp.mp.dps=300
    blocks=[Block(b['Frame'],b['Rows'],b['Entries']) for b in p['Blocks']]
    scope=dict(N=3,RetainedGramBlocks=146,OmittedGramBlocks=12,AllFormalWardRowsApplied=True,
        PhysicalDomainAdmissionProven=False,OriginalOperatorIdentitiesProven=False,ConditionalNumericalDiagnostic=True)
    problem=Problem(8,scope,['z%d'%i for i in range(p['Dimension'])],blocks,p['Observables'],
        dict(InputArtifact=C['InputArtifact'],InputSHA256=C['InputSHA256'],ReconstructionBatchID=p['Provenance']['ReconstructionBatchID'],
             SourcePins=C['SourcePins'],Normalization='canonical brackets divided by3; x2=R2/27; K=T/27'))
    path=D/'conditional-problem.json';problem.save(path)
    doc=json.loads(path.read_text());doc['conventions']='SU(3) physical_model and source pins; canonical brackets divided by3; x2=R2/27; K=T/27'
    path.write_text(json.dumps(doc,separators=(',',':')));assert Problem.load(path)==problem
    from su3_fixed_x2_specialization_20261126 import specialize_fixed_k
    specialized,fixed_proof=specialize_fixed_k(problem,C['FixedX2'],C['Direction'])
    assert len(specialized.blocks)==146 and len(specialized.coordinates)==p['Dimension']-1
    with gzip.open(D/'fixed-lift.pkl.gz','wb') as stream:pickle.dump(fixed_proof,stream,protocol=4)
    save('fixed-specialization-summary.json',dict(ExactFixedConstraintVerified=True,AllGramCoefficientsVerified=True,FixedX2=C['FixedX2'],Direction=C['Direction'],Coordinates=len(specialized.coordinates),Blocks=146,LiftSHA256=digest(D/'fixed-lift.pkl.gz')))
    with gzip.open(D/'specialized-sdp.pkl.gz','wb') as f:pickle.dump(specialized,f,protocol=4)
    solver_sdp=specialized;digits=int(C['Precision']*.29);initial=[]
    if C.get('Equilibrated'):
        from su3_exact_equilibration_20261126 import equilibrate,magnitude
        solver_sdp,proof=equilibrate(specialized,C['Precision'])
        proof['UnscaledSDPSHA256']=digest(D/'specialized-sdp.pkl.gz')
        save('solver-map.json',proof);digits=proof['PMPDecimalDigits']
        norm=max([mp.mpf(1)]+[mp.fsum(magnitude(a[0])*(1 if i==j else 2) for (i,j),a in m.items()) for _,m in solver_sdp.blocks])
        cscale=max([mp.mpf(1)]+[magnitude(q) for q in solver_sdp.objective[1].values()])
        primal='1e%d'%math.ceil(math.log10(cscale));dual='1e%d'%math.ceil(math.log10(norm))
        initial=['--initialMatrixScalePrimal',primal,'--initialMatrixScaleDual',dual]
        report('exact-equilibration-verified',Coefficients=proof['VerifiedCoefficients'],PMPDigits=digits,InitialPrimal=primal,InitialDual=dual)
    save('model-summary.json',dict(Complete=True,Conditional=True,PhysicalCertificate=False,
        Coordinates=len(specialized.coordinates),Blocks=len(specialized.blocks),
        RealPSDDimensions=[n for n,_ in specialized.blocks],Objective=C['Direction']+' K=T/27',
        FixedX2=C['FixedX2'],Direction=C['Direction'],AddedTraceCaps=False,ProblemPath=str(path),ProblemSHA256=digest(path),
        InputArtifact=C['InputArtifact'],InputSHA256=C['InputSHA256'],PhysicalAdmissionPending=True))
    report('checking-SDPB-runtime')
    assert command(1,'sdpb',['--help'],'runtime-help.log')==0
    helptext=(D/'runtime-help.log').read_text();assert 'maxSharedMemory' in helptext
    report('writing-PMP',Coordinates=len(specialized.coordinates),Blocks=len(specialized.blocks),PrecisionBits=C['Precision'])
    sdp.write_pmp(solver_sdp,D/'pmp.json',digits=digits)
    assert command(1,'/usr/bin/test',['-r','/work/pmp.json'],'mount-check.log')==0
    assert command(1,'/usr/bin/test',['-w','/work'],'mount-check.log')==0
    report('pmp2sdp',PMPBytes=(D/'pmp.json').stat().st_size)
    rc=command(1,'pmp2sdp',['--input',str(D/'pmp.json'),'--output',str(D/'sdp'),'--precision',str(C['Precision'])],'pmp2sdp.log')
    assert rc==0,('pmp2sdp failed',rc)
    save('prepared.json',dict(Complete=True,FixedX2=C['FixedX2'],Direction=C['Direction'],Blocks=146,Coordinates=len(specialized.coordinates),InputSHA256=C['InputSHA256'],FixedLiftSHA256=digest(D/'fixed-lift.pkl.gz'),ExactEquilibration=True))
    report('SDPB-iterating',Processes=C['Processes'],PrecisionBits=C['Precision'])
    rc=command(C['Processes'],'sdpb',['--sdpDir',str(D/'sdp'),'--outDir',str(D/'out'),
        '--checkpointDir',str(D/'ck'),'--precision',str(C['Precision']),'--maxIterations','1000',
        '--dualityGapThreshold','1e-12','--primalErrorThreshold','1e-20','--dualErrorThreshold','1e-20',
        '--maxSharedMemory','4G','--checkpointInterval','600','--writeSolution','x,y,X','--noFinalCheckpoint']+initial,'sdpb.log')
    it=sdp._last_iterate(D/'out');mp.mp.dps=220
    text=(D/'out/out.txt').read_text()
    pobj=mp.mpf(re.search(r'primalObjective\s*=\s*([^;]+)',text)[1])
    dobj=mp.mpf(re.search(r'dualObjective\s*=\s*([^;]+)',text)[1])
    sign=1 if C['Direction']=='lower' else -1
    result=dict(ConditionalOnFormalWardSystem=True,PhysicalCertificate=False,Accepted=False,
        OriginalCoordinateAuditComplete=False,RequestedOriginalAuditThreshold='1e-7',
        FixedX2=C['FixedX2'],Direction=C['Direction'],Objective='K=T/27',
        SolverExitCode=rc,SolverIterate=it,CandidateKBoundary=str(-sign*pobj),
        CandidateKPoint=str(-sign*dobj),Gap=str(abs(pobj-dobj)),
        SourceModelSHA256=digest(path),PrecisionBits=C['Precision'])
    save('candidate-result.json',result);report('conditional-K-candidate-written',SolverExitCode=rc,Terminate=it['terminate'])
if __name__=='__main__':
    try:main()
    except Exception:
        save('failure.json',dict(Error=traceback.format_exc()));report('failed',Error=traceback.format_exc());raise
