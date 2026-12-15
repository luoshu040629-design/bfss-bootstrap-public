"""Verify compact finite-N results and exact mathematical regressions; no HPC jobs."""
import ast,json,sys,unittest
from decimal import Decimal,localcontext
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT),str(ROOT/'source/ch04'),str(ROOT/'source/ch04/fusion_level10'),
              str(ROOT/'source/ch04/full_color_rotation/vendor')]

def verify_data():
    data=json.loads((ROOT/'results/ch04/su3_complete/figure-data.json').read_text())
    model=json.loads((ROOT/'results/ch04/su3_complete/model-sizes.json').read_text())
    for row in model['Levels'].values():assert row['RawCoordinates']-row['EqualityRank']==row['FreeVariables']
    assert model['Levels']['10']['FreeVariables']+1==model['FreeRadiusVariables']==489
    assert model['AmbientCoordinates']-model['InvisibleGauges']-model['FixedNormalizationAndRadius']==6650
    assert model['TopSourceComplexRows']*2==model['TopSourceRealRows']==20946
    assert sum(2*x+4*p+3*f!=19 for x,p,f in model['SourceGrade19Contents'])==0
    tip=data['RightEndpoint'];assert tip['OriginalMomentGramPSDAllCertified'] and tip['OriginalDualPSDAllCertified']
    assert tip['BothObservablesFromSameTerminalVectorAsOriginalAudit'] and not tip['OriginalAuditPending']
    assert tip['CandidateOnly'] and not tip['StrictBoundCertified'] and not tip['ExactOriginalDualStationarity']
    assert data['KCurves']['10'][0]==data['KCurves']['10'][-1]==[float(tip['X2']),float(tip['K'])]
    for name in ['level10-lower','level10-upper']:
        assert data['R4Curves'][name][-1]==[float(tip['X2']),float(tip['NormalizedR4'])]
    with localcontext() as ctx:
        ctx.prec=100
        assert abs(Decimal(tip['PhysicalR4'])/729-Decimal(tip['NormalizedR4']))<Decimal('1e-60')
    assert len(data['KLowerLevelFixedSamples'])==76 and len(data['KLevel10FixedSamples'])==30
    assert len(data['StoredR4Directions'])==71 and data['R4AuditedFixedDirections']==63
    assert all(not row.get('StrictBoundCertified',False) for row in data['StoredR4Directions'])
    for p in (ROOT/'source/ch04').rglob('*.py'):ast.parse(p.read_text(encoding='utf-8-sig'),filename=str(p))
    return {'FixedRadiusVariables':488,'FreeRadiusVariables':489,'OriginalPSDRealBlocks':348,
            'NumericalCandidatesNotPromotedToStrictBounds':True}

def main():
    metadata=verify_data()
    modules=['test_ward_closure','test_auxiliary_realification','test_joint_nuisance','test_gauged_exact',
             'test_exact_dixon_batch','test_q2_rref','test_modular_left_projection','test_screened_projection',
             'test_selected_rows','test_verified_raw_selection','test_raw_row_selection','test_graded_projection',
             'test_homogeneous_source','test_integer_tail','test_stageb_optimization']
    suite=unittest.defaultTestLoader.loadTestsFromNames(['source.ch04.fusion_level10.'+name for name in modules])
    result=unittest.TextTestRunner(verbosity=1).run(suite)
    if not result.wasSuccessful():raise SystemExit(1)
    from quadratic_channels import verify
    quadratic=verify()
    print(json.dumps(dict(Passed=True,RegressionTests=result.testsRun,Model=metadata,Quadratic=quadratic,
                         ClusterJobsSubmitted=False),indent=2))

if __name__=='__main__':main()
