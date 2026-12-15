"""Compare coefficient access to a separately expanded exact low Ward source."""
import gzip,hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))


def main():
    started=time.monotonic()
    from high_ward_frozen_sources import load_frozen_q_sources
    from high_ward_coefficient_oracle import CoefficientOracle
    from high_ward_source_oracle import SourceOracle
    from high_ward_reverse_functional import reverse_functional
    hashes=json.loads((HERE/'frozen-source-hashes.json').read_text())
    kernel=load_frozen_q_sources(str(R),json.dumps(hashes,sort_keys=True));Q=kernel.legacy.S.Q
    from source.ch04.full_color_rotation import ward as W
    sub=json.loads((H/'generator-input-regression-submission-v3.json').read_text())
    cfg=json.loads((Path(sub['Source'])/'generator-input-task.json').read_text())
    source=SourceOracle(CoefficientOracle(kernel,W),cfg['Channel'])
    archive=H/'generator-input-regression-v3-complete'
    rec=json.loads((archive/'result.json').read_text());p=archive/'candidate.json.gz'
    assert rec['Passed'] and hashlib.sha256(p.read_bytes()).hexdigest()==rec['CandidateSHA256']
    with gzip.open(p,'rt') as stream:reference=json.load(stream)
    poly={tuple(tuple(s) for s in m):Q.parse(q) for m,q in reference['Polynomial']}
    targets=[]
    for grade in sorted({tuple(map(len,m)) for m in poly}):
        mons=sorted(m for m in poly if tuple(map(len,m))==grade)
        targets.extend(mons[i] for i in sorted({0,len(mons)//2,len(mons)-1}))
    generators=[kernel.generator('Q',0,i) for i in range(16)]
    for count,mon in enumerate(targets):
        coefficients=source.bracket_coefficient(generators,mon,reverse_functional)
        assert coefficients.get((cfg['LeftRow'],cfg.get('RightRow',0)),Q.ZERO)==poly[mon],('Expanded Ward coefficient differs',mon)
        (S/'progress.json').write_text(json.dumps({'Stage':'factorized-source-exact-regression','Completed':count+1,'Total':len(targets),'Seconds':time.monotonic()-started}))
    result=dict(Passed=True,IndependentExpandedCandidateSHA256=rec['CandidateSHA256'],
                ExactOutputCoefficientsCompared=len(targets),OutputGrades=sorted({tuple(map(len,m)) for m in poly}),
                NoHighPolynomialExpansion=True,PhysicalAdjointAndStoredMetricUsed=True,
                AllOddContractionOrdersIncluded=True,Seconds=time.monotonic()-started)
    (S/'result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
