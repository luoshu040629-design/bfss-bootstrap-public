"""Unshifted original-coordinate numerical audit, including absolute spectral traces."""
import datetime,gzip,hashlib,json,multiprocessing as multiprocessing,os,pickle,re,shutil,traceback
from pathlib import Path
import mpmath as mp
from su3_original_cone_audit_math_20261126 import scalar,evaluate,realified,spectral_checks
C=json.loads(Path(os.environ['SU3_ORIGINAL_AUDIT_CONFIG']).read_text());D=Path(C['Directory']);R=Path(C['Root']);RUN=Path(C['SolverDirectory'])
NORMAL=FORMAL=POINT=REDUCED=SCALE=None
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def save(p,v):
    t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(v,indent=2));t.replace(p)
def report(phase,**extra):
    v=dict(Time=datetime.datetime.now().isoformat(),JobID=os.environ['SLURM_JOB_ID'],Phase=phase,PhysicalCertificate=False,**extra)
    save(D/'progress.json',v);print(json.dumps(v),flush=True)
def number(v):return mp.nstr(v,mp.mp.dps)
def vector(p):
    words=p.read_text().split();n,m=map(int,words[:2]);assert m==1 and len(words)==2+n
    return [mp.mpf(v) for v in words[2:]]
def audit_block(index):
    b=NORMAL['Blocks'][index];reduced=FORMAL['Blocks'][index];proof=FORMAL['CommonKernelProofs'][index]
    assert b['Frame']==reduced['Frame']==proof['Frame']
    keep=proof['Keep'];assert reduced['Rows']==[b['Rows'][i] for i in keep]
    n,entries,complex_=realified(b);nr=REDUCED.blocks[index][0];k=len(keep)
    assert nr in (k,2*k)
    selected=keep+([len(b['Rows'])+i for i in keep] if nr==2*k else [])
    assert nr==k or complex_
    raw=vector(D/'solution'/('x_%d.txt'%index));assert len(raw)==nr*(nr+1)//2
    xr=mp.zeros(nr);offset=0
    for j in range(nr):
        for i in range(j+1):
            v=raw[offset] if i==j else raw[offset]/2
            if SCALE:v*=mp.mpf(2)**(SCALE['CongruencePowersOfTwo'][index][i]+SCALE['CongruencePowersOfTwo'][index][j])
            xr[i,j]=xr[j,i]=v;offset+=1
    xo=mp.zeros(n)
    for i,oi in enumerate(selected):
        for j,oj in enumerate(selected):xo[oi,oj]=xr[i,j]
    primal=mp.zeros(n);constant=mp.mpf(0);coefficients={}
    for (i,j),a in entries.items():
        primal[i,j]=primal[j,i]=evaluate(a,POINT)
        weight=xo[i,j]*(1 if i==j else 2)
        if weight:
            constant+=weight*scalar(a[0])
            for q,c in a[1]:coefficients[q]=coefficients.get(q,mp.mpf(0))+weight*scalar(c)
    metric=spectral_checks(primal,xr,selected)
    direct=mp.fsum(xo[i,j]*primal[i,j] for i in range(n) for j in range(n))
    result=dict(Block=index,Frame=b['Frame'],OriginalRealOrder=n,ReducedRealOrder=nr,
        Metrics={k:number(v) for k,v in metric.items()},DirectTrace=number(direct),
        SpectralTraceIdentityResidual=number(abs(direct-metric['signed_trace'])),
        ConstantContribution=number(constant),CoefficientContributions={str(k):number(v) for k,v in coefficients.items()})
    return result
def main():
    global NORMAL,FORMAL,POINT,REDUCED,SCALE
    mp.mp.dps=260
    for p,sha in C['SourcePins'].items():assert digest(p)==sha
    target=json.loads((RUN/'config.json').read_text())
    assert target['InputSHA256']==C['FormalArtifactSHA256']
    candidate=json.loads((RUN/'candidate-result.json').read_text()) if (RUN/'candidate-result.json').exists() else {}
    needed=['out.txt','y.txt']+['x_%d.txt'%i for i in range(146)]
    missing=[n for n in needed if not (RUN/'out'/n).exists()]
    if missing:
        save(D/'audit-result.json',dict(NumericalAuditPassed=False,PhysicalCertificate=False,Status='no-complete-candidate',Missing=missing,SolverJobID=C['SolverJobID']))
        report('no-complete-candidate',MissingFiles=len(missing));return
    report('snapshotting-candidate')
    solution=D/'solution';solution.mkdir(exist_ok=True);provenance=[]
    for name in needed:
        p=RUN/'out'/name;q=solution/name;shutil.copy2(p,q)
        assert digest(p)==digest(q);provenance.append(dict(Name=name,SHA256=digest(q)))
    assert digest(target['InputArtifact'])==C['FormalArtifactSHA256']
    with gzip.open(target['InputArtifact'],'rb') as f:FORMAL=pickle.load(f)
    for p,sha in FORMAL['FormalReductionProvenance']['SourcePins'].items():assert digest(p)==sha
    normal_state=json.loads((R/'reconstructed-pencil-20261125/current-state.json').read_text())
    assert normal_state['SHA256']==FORMAL['FormalReductionProvenance']['InputSHA256']
    assert digest(normal_state['Artifact'])==normal_state['SHA256']
    with gzip.open(normal_state['Artifact'],'rb') as f:NORMAL=pickle.load(f)
    from su3_full_20261121.vendor.bfss import sdp
    with gzip.open(RUN/'specialized-sdp.pkl.gz','rb') as f:REDUCED=pickle.load(f)
    if (RUN/'solver-map.json').exists():
        SCALE=json.loads((RUN/'solver-map.json').read_text());assert SCALE['ExactEquivalenceChecked']
        assert SCALE['UnscaledSDPSHA256']==digest(RUN/'specialized-sdp.pkl.gz')
    z=vector(solution/'y.txt');assert len(z)==len(REDUCED.coordinates)
    if SCALE:
        assert len(SCALE['CoordinatePowersOfTwo'])==len(z)
        z=[v*mp.mpf(2)**e for v,e in zip(z,SCALE['CoordinatePowersOfTwo'])]
    summary=json.loads((RUN/'fixed-specialization-summary.json').read_text())
    assert summary['LiftSHA256']==digest(RUN/'fixed-lift.pkl.gz') and summary['AllGramCoefficientsVerified']
    with gzip.open(RUN/'fixed-lift.pkl.gz','rb') as stream:fixed=pickle.load(stream)
    assert fixed['ExactFixedConstraintVerified'] and fixed['ObjectiveVerified']
    indices=fixed['RetainedFormalCoordinates'];assert REDUCED.coordinates==['z%d'%i for i in indices]
    assert len(indices)==len(z)==FORMAL['Dimension']-1
    full=[mp.mpf(0)]*FORMAL['Dimension']
    for i,v in zip(indices,z):full[i]=v
    const,linear=fixed['EliminatedExpression']
    full[fixed['EliminatedFormalCoordinate']]=scalar(const)+mp.fsum(scalar(q)*full[k] for k,q in linear.items())
    z=full
    retained=FORMAL['WardEliminationProof']['RetainedNormalizedCoordinates'];POINT=[mp.mpf(0)]*NORMAL['NormalizedDimension']
    for i,v in zip(retained,z):POINT[i]=v
    assert len(NORMAL['Blocks'])==len(FORMAL['Blocks'])==146
    report('auditing-original-cones',Blocks=146,Digits=mp.mp.dps,Processes=C['Processes'])
    blocks=[];(D/'blocks').mkdir(exist_ok=True)
    with multiprocessing.get_context('fork').Pool(C['Processes']) as pool:
        for v in pool.imap_unordered(audit_block,range(146)):
            save(D/'blocks'/('block-%03d.json'%v['Block']),v);blocks.append(v)
            report('auditing-original-cones',CompletedBlocks=len(blocks),Blocks=146,LastFrame=v['Frame'])
    blocks.sort(key=lambda v:v['Block'])
    objective=NORMAL['Observables']['T'];sign=fixed['ObjectiveSign'];point=sign*evaluate(objective,POINT)/27
    residual=[mp.mpf(0)]*len(POINT)
    for i,q in objective[1]:residual[i]=sign*scalar(q)/27
    beta=sign*scalar(objective[0])/27
    for b in blocks:
        beta-=mp.mpf(b['ConstantContribution'])
        for k,v in b['CoefficientContributions'].items():residual[int(k)]-=mp.mpf(v)
    radius=NORMAL['Observables']['R2'];radius_coeff=dict(radius[1])
    pivot_normal=retained[fixed['EliminatedFormalCoordinate']]
    equality_multiplier=residual[pivot_normal]/scalar(radius_coeff[pivot_normal])
    radius_target=mp.mpf(fixed['FixedR2'].numerator)/fixed['FixedR2'].denominator
    hconst=scalar(radius[0])-radius_target
    beta-=equality_multiplier*hconst
    for k,q in radius[1]:residual[k]-=equality_multiplier*scalar(q)
    hvalue=evaluate(radius,POINT)-radius_target
    ward=FORMAL['WardEliminationProof']['UnitPivotWitnesses']
    multipliers={str(w['OriginalRealRow']):number(residual[w['NormalizedCoordinate']]) for w in ward}
    stationarity=max((abs(residual[i]) for i in retained),default=mp.mpf(0))
    lift=mp.mpf(0)
    for before,after in zip(NORMAL['OriginalRealForms'],FORMAL['OriginalRealForms']):
        lift=max(lift,abs(evaluate(before,POINT)-evaluate(after,z)))
    ward_error=max((abs(evaluate(w[k],POINT)) for w in NORMAL['ProposedWardForms'] for k in ('Re','Im')),default=mp.mpf(0))
    signed=mp.fsum(mp.mpf(b['Metrics']['signed_trace']) for b in blocks)
    absolute=mp.fsum(mp.mpf(b['Metrics']['spectral_absolute_trace']) for b in blocks)
    text=(solution/'out.txt').read_text()
    solver_primal=mp.mpf(re.search(r'primalObjective\s*=\s*([^;]+)',text)[1])
    solver_dual=mp.mpf(re.search(r'dualObjective\s*=\s*([^;]+)',text)[1])
    metrics=dict(K_point=sign*point,K_certificate=sign*beta,fixed_x2_residual=abs(hvalue)/27,absolute_gap=abs(point-beta),
        original_stationarity=stationarity,original_primal_lift=lift,original_Ward_residual=ward_error,
        original_primal_PSD_violation=max(mp.mpf(0),-min(mp.mpf(b['Metrics']['primal_min']) for b in blocks)),
        original_dual_PSD_violation=max(mp.mpf(0),-min(mp.mpf(b['Metrics']['dual_min']) for b in blocks)),
        sum_absolute_block_traces=mp.fsum(abs(mp.mpf(b['DirectTrace'])) for b in blocks),
        sum_spectral_absolute_complementarity=absolute,signed_complementarity=signed,
        complementarity_identity_residual=abs(point-beta-signed-mp.fdot(residual,POINT)-equality_multiplier*hvalue),
        point_vs_solver=abs(point+solver_dual),certificate_vs_solver=abs(beta+solver_primal),
        maximum_spectral_trace_identity_residual=max(mp.mpf(b['SpectralTraceIdentityResidual']) for b in blocks))
    tolerance=mp.mpf('1e-7')
    checked=[k for k in metrics if k not in ('K_point','K_certificate','signed_complementarity')]
    checks={k:metrics[k]<=tolerance for k in checked};passed=all(checks.values())
    result=dict(Status='conditional-numerical-audit-passed' if passed else 'numerical-audit-failed',
        NumericalAuditPassed=passed,PhysicalCertificate=False,ConditionalOnFormalWardSystem=True,
        OriginalOperatorIdentitiesProven=False,PhysicalWardAdmissionProven=False,Threshold='1e-7',Digits=260,FixedX2=target['FixedX2'],ExactFixedX2=str(fixed['FixedX2']),Direction=fixed['Direction'],FixedEqualityMultiplier=number(equality_multiplier),
        Metrics={k:number(v) for k,v in metrics.items()},Checks=checks,WardEqualityMultipliers=multipliers,
        BlocksAudited=146,OriginalCoordinates=len(POINT),FreeCoordinates=len(indices),
        SolverJobID=C['SolverJobID'],SourceCandidate=candidate,SourceFiles=provenance,
        FormalArtifactSHA256=C['FormalArtifactSHA256'],SourcePins=C['SourcePins'])
    save(D/'audit-result.json',result);report(result['Status'],Passed=passed,Failed=[k for k,v in checks.items() if not v])
if __name__=='__main__':
    try:main()
    except Exception:
        save(D/'failure.json',dict(Error=traceback.format_exc()));report('failed',Error=traceback.format_exc());raise
