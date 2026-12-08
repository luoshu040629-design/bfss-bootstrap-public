"""Audit and stage compatible archives. Production publication is a separate action."""
import datetime,gzip,hashlib,importlib.util,json,os,pickle,traceback
from pathlib import Path
import numpy as np
from su3_independent_residue_audit_20261126 import verify_residue
C=json.loads(Path(os.environ['STRUCTURED_AUDIT_CONFIG']).read_text());D=Path(C['Directory']);R=Path(C['Root']);JOB=os.environ['SLURM_JOB_ID']
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def save(p,v):
    t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(v,indent=2));t.replace(p)
def dump(p,v):
    t=p.with_name(p.name+'.tmp')
    with gzip.open(t,'wb') as f:pickle.dump(v,f,protocol=4)
    t.replace(p)
def report(phase,**extra):
    v=dict(JobID=JOB,Time=datetime.datetime.now().isoformat(),Phase=phase,SDPReady=False,**extra)
    save(D/'progress.json',v);print(json.dumps(v),flush=True)
def main():
    for p,sha in C['Sources'].items():assert digest(p)==sha
    trial=Path(C['TrialResult']);assert digest(trial)==C['TrialResultSHA256']
    t=json.loads(trial.read_text());assert t['CompleteFormReconstruction'] and t['CompleteObservableReconstruction']
    assert t['Proof']['Complete'] and t['Proof']['Fresh']['Passed'] and not t['SDPReady']
    for p,sha in t['SourceHashes'].items():assert digest(p)==sha
    pc=len(t['PrimeCoefficientArtifacts']);assert t['Proof']['FreshPrimeIndex']==pc-1
    cp=Path(t['CandidatePath']);assert digest(cp)==t['CandidateSHA256']
    with gzip.open(cp,'rb') as f:candidate=pickle.load(f)
    pairs=candidate['Coefficients'];shape=tuple(candidate['Shape']);form_rows=candidate['FormRowCount']
    names=candidate['ObservableNames'];assert names and shape[0]==form_rows+2*len(names)
    stage=R/'cached-form-reduction-20261124'
    inv=json.loads((stage/'form-inventory.json').read_text());rank=json.loads((stage/'modular-rank.json').read_text())
    assert candidate['RankSignature']==t['RankSignature']==rank['Signature']==inv['Signature']
    assert shape[1]==rank['Rank'] and form_rows==2*len(inv['Labels'])
    proof=[]
    for pi,record in enumerate(t['PrimeCoefficientArtifacts']):
        assert record['PrimeIndex']==pi
        p=Path(record['Path']);meta=json.loads(p.with_suffix('.json').read_text())
        assert digest(p)==record['SHA256']==meta['SHA256']
        assert meta['Signature']==rank['Signature'] and meta['PrimeIndex']==pi and meta['K']==rank['K']
        op=Path(record['Observables']['Path']);om=op.with_suffix('.json')
        assert digest(om)==record['Observables']['MetadataSHA256'];md=json.loads(om.read_text())
        assert md['PrimeIndex']==pi and md['RankSignature']==rank['Signature'] and md['K']==rank['K']
        assert digest(op)==record['Observables']['SHA256']==md['SHA256']
        with np.load(p) as z:res=[z['Rational'].copy(),z['Sqrt2'].copy()]
        with np.load(op) as z:res=[np.concatenate((a,z[k])) for a,k in zip(res,('Rational','Sqrt2'))]
        q=meta['Prime'][0]
        assert all(np.all(a>=0) and np.all(a<q) for a in res)
        assert verify_residue(pairs,shape,res,q),('independent coefficient verification failed',pi)
        proof.append(dict(PrimeIndex=pi,Prime=q,FormsSHA256=record['SHA256'],ObservablesSHA256=record['Observables']['SHA256'],AllEntriesIncludingZerosVerified=True))
        del res
        report('independent-prime-verified',PrimeIndex=pi,PrimeCount=pc)
    compiler=Path(C['Compiler']);spec=importlib.util.spec_from_file_location('frozen_pencil_compiler',compiler)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    rows=m.sparse_rows(pairs,shape[0],rank['Rank'])
    manifest=R/'partial146-modular-stage/manifest.json';md=json.loads(manifest.read_text())
    expected=hashlib.sha256(json.dumps(dict(Labels=inv['Labels'],Inputs=inv['Inputs'],ManifestSHA256=digest(manifest)),sort_keys=True).encode()).hexdigest()
    assert expected==rank['Signature']
    report('checking-exact-pivot-and-Hermitian-bookkeeping')
    pencil=m.compile_pencil(inv,rank,md,rows[:form_rows],names,rows[form_rows:])
    assert pencil['NormalizationBackMapExact'] and len(pencil['Blocks'])==146
    save(D/'independent-audit.json',dict(Passed=True,PrimeCount=pc,RankSignature=rank['Signature'],AllResidues=proof,
        ExactCoordinateBookkeeping=True,Blocks=146,Observables=names,NormalizedDimension=pencil['NormalizedDimension'],
        CandidateSHA256=t['CandidateSHA256'],SourceHashes=C['Sources'],
        ExactOperatorIdentitiesProven=False,PhysicalWardAdmissionProven=False,SDPReady=False))
    batchid=hashlib.sha256((rank['Signature']+'|'+t['CandidateSHA256']+'|'+digest(D/'independent-audit.json')).encode()).hexdigest()
    forms={k:v for k,v in pairs.items() if k[0]<form_rows}
    chunk=D/'forms-coefficients.pkl.gz'
    dump(chunk,dict(Signature=rank['Signature'],BatchID=batchid,RowStart=0,RowStop=form_rows,Coefficients=forms))
    archive=D/'reconstruction.json'
    save(archive,dict(Signature=rank['Signature'],BatchID=batchid,RationalReconstructionComplete=True,HeldOutPrimeVerified=True,
        PrimeCount=pc,HeldOutPrimeIndex=pc-1,RealForms=form_rows,Rank=rank['Rank'],WardConstraintsApplied=False,
        Chunks=[dict(Path=str(chunk),SHA256=digest(chunk),BatchID=batchid,RowStart=0,RowStop=form_rows)],
        Method='structured denominator reconstruction with independent full-residue audit',
        IndependentAudit=str(D/'independent-audit.json'),IndependentAuditSHA256=digest(D/'independent-audit.json'),
        ExactOperatorIdentitiesProven=False,PhysicalWardAdmissionProven=False,SDPReady=False))
    obs=D/'reconstructed-map.pkl.gz'
    dump(obs,dict(Coefficients={(i-form_rows,j):v for (i,j),v in pairs.items() if i>=form_rows},Names=names,Pivots=rank['Pivots'],RankSignature=rank['Signature']))
    oi=json.loads((R/'observable-input-stage-20261124/summary.json').read_text());assert oi['Names']==names
    save(D/'observable-summary.json',dict(Complete=True,ModularSpanVerified=True,HeldOutPrimeVerified=True,PrimeCount=pc,HeldOutPrimeIndex=pc-1,
        CoordinateRank=rank['Rank'],Names=names,RankSignature=rank['Signature'],MapSHA256=digest(obs),PlottingMap=oi['PlottingMap'],
        IndependentAudit=str(D/'independent-audit.json'),IndependentAuditSHA256=digest(D/'independent-audit.json'),
        ExactOperatorIdentitiesProven=False,WardConstraintsApplied=False,SDPReady=False))
    dump(D/'checked-normalized-pencil.pkl.gz',pencil)
    save(D/'publication-ready.json',dict(Ready=True,JobID=JOB,PrimeCount=pc,RankSignature=rank['Signature'],BatchID=batchid,
        Archive=str(archive),ArchiveSHA256=digest(archive),ObservableMap=str(obs),ObservableMapSHA256=digest(obs),
        ObservableSummary=str(D/'observable-summary.json'),ObservableSummarySHA256=digest(D/'observable-summary.json'),
        IndependentAudit=str(D/'independent-audit.json'),IndependentAuditSHA256=digest(D/'independent-audit.json'),
        PhysicalWardAdmissionProven=False,ExactOperatorIdentitiesProven=False,SDPReady=False))
    report('independent-audit-and-staging-complete',PrimeCount=pc,Blocks=146,NormalizedDimension=pencil['NormalizedDimension'])
if __name__=='__main__':
    try:main()
    except Exception:
        save(D/'failure.json',dict(Error=traceback.format_exc()));report('failed',Error=traceback.format_exc());raise
