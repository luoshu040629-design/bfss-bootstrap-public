"""Pull SDPB dual matrices through every exact reduction to all native K10 cones."""
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import gmpy2 as g
from flint import ctx
from build_radial_sdp import read, readgz, savegz
from close_exact_dynamics import dec, enc, substitute
from fermionic_kinematics import HERE, ONE, ZERO, Q2, plus, accumulate
from verify_original_bound import underlying, pullback
from check_moment_witness import interval
from audit_radial import positive, remove_equalities
from prepare_radial import algebraic


def num(v):
    return algebraic(*v.pair())


def main(full, solve):
    g.get_context().precision=1280
    ctx.prec=768
    configuration=read(solve/'configuration.json')
    outer=Path(configuration.get('native_root',str(full/'outer')))
    cascade=read(outer/'cascade.json')
    final=HERE/cascade[-1]['model']
    reduced=read(final/'reduced/manifest.json')
    native=read(full/'model.json')
    eq=readgz(full/'equality-map.json.gz')
    initial_audit={}
    if native['case'].get('initial_E_and_F2_used_as_constraints'):
        from energy_observables import energy_rows
        closed=readgz(HERE/'closed-dynamics/source-and-closure.json.gz')
        boundary=readgz(HERE/'thermal-boundary/maps.json.gz')
        used={j:i for i,j in enumerate(eq['used_ids'])}
        chart=[dec(row) for row in eq['map']]
        energy=energy_rows(closed)
        values={'thermal':{'kinetic':'397/75','potential':'49/10'},
                'squeezed':{'kinetic':'6352/1323','potential':'9529569/1600000'}}
        offset=(native.get('time_test_degree',2)+1)*closed['l']
        for state,expected in values.items():
            transform=[dec(row) for row in boundary[state]]
            for observable,value in expected.items():
                row=substitute(energy[observable],transform)
                packed={used[j+offset] if j!=-1 else -1:v for j,v in row.items()}
                assert substitute(packed,chart)=={-1:Q2(value)}, 'Initial energy is not fixed by the original equations'
                initial_audit[state+'_'+observable]=value
    fixed_four=native['case'].get('fixed_initial_fourfermion')
    if fixed_four:
        from fourpoint_observables import rows as four_rows
        closed=readgz(HERE/'closed-dynamics/source-and-closure.json.gz')
        boundary=readgz(HERE/'thermal-boundary/maps.json.gz')
        used={j:i for i,j in enumerate(eq['used_ids'])}
        chart=[dec(row) for row in eq['map']]
        offset=(native.get('time_test_degree',2)+1)*closed['l']
        for state in ('thermal','squeezed'):
            transform=[dec(row) for row in boundary[state]]
            for observable,value in fixed_four.items():
                row=substitute(four_rows(closed)[observable],transform)
                packed={used[j+offset] if j!=-1 else -1:v for j,v in row.items()}
                assert substitute(packed,chart)=={-1:Q2(*value)}, 'Initial four-fermion pair is not fixed in the native equations'
                initial_audit[state+'_'+observable]=value
    tr=read(solve/'transform.json')
    if configuration.get('source_projection')=='identity':
        congruences={b['tag']:[{j:ONE} for j in range(b['d'])] for b in native['source_blocks']}
    else:
        congruences={k:[dec(v) for v in rows] for k,rows in readgz(outer/'congruences.json.gz').items()}
    reports={}
    for side, sign in [('lower',-1),('upper',1)]:
        mats=[{} for _ in reduced['cones']]
        for k,part in enumerate(tr['blocks']):
            text=(solve/side/'out'/f'x_{k}.txt').read_text().split()
            group=part['group'];ex=part['row_exponents'];values=iter(text[2:])
            assert int(text[0])==len(group)*(len(group)+1)//2 and text[1]=='1'
            for a,i in enumerate(group):
                for b,j in enumerate(group[:a+1]):
                    w=Q2(str(Fraction(next(values))*Fraction(2)**(ex[a]+ex[b])))
                    if i!=j:w=w/Q2(2)
                    if w:mats[part['block']][i,j]=w
            assert next(values,None) is None
        for previous,current in reversed(list(zip(cascade,cascade[1:]))):
            mats=pullback(HERE/previous['model'],HERE/current['model'],mats)
        mats=underlying(outer,mats)
        blocks=read(outer/'model.json')['source_blocks']
        projected={b['tag']:mat for b,mat in zip(blocks,mats,strict=True)}
        grad={j:v*sign for j,v in dec(native['source_objective']).items()}
        checks=[]
        native_multipliers=[]
        for block in native['source_blocks']:
            tag=block['tag'];C={}
            if tag in projected:
                V=congruences[tag]
                for (i,j),v in projected[tag].items():
                    for s,t in ([(i,j)] if i==j else [(i,j),(j,i)]):
                        for r,w in V[s].items():
                            for c,z in V[t].items():
                                if r>=c:accumulate(C,(r,c),v*w*z)
            # Check only the supported principal submatrix; all omitted rows
            # and columns of the full native multiplier are exactly zero.
            ids=sorted({i for i,j in C}|{j for i,j in C})
            packed=[num(C.get((i,j),ZERO)) for a,i in enumerate(ids) for j in ids[:a+1]]
            psd=True if not ids else positive(packed,len(ids),'5e-7')
            checks.append(dict(tag=tag,native_order=block['d'],support=len(ids),PSD_with_tolerance=bool(psd)))
            raw=readgz(full/block['file'])['source']
            for (i,j),v in C.items():
                plus(grad,dec(raw[i*(i+1)//2+j]),v if i==j else Q2(2)*v)
            native_multipliers.append([[i,j,v.pair()] for (i,j),v in sorted(C.items())])
        constant=num(grad.pop(-1,ZERO))
        gradient=[num(grad.get(j,ZERO)) for j in range(len(eq['map']))]
        coeff=remove_equalities(eq['rows'],gradient.copy())
        for (row,c),w in zip(eq['rows'],coeff):
            if w:
                constant-=w*algebraic(*c)
                for j,v in row:gradient[j]-=w*algebraic(*v)
        residual=max(map(abs,gradient),default=g.mpfr(0))
        bound=sign*constant
        old=read(solve/side/'native-audit.json')
        drift=abs(bound-g.mpfr(old['bound']))
        passed=all(c['PSD_with_tolerance'] for c in checks) and residual<g.mpfr('1e-8') and drift<g.mpfr('1e-8')
        result=dict(side=side,time=native['time'],observable=native['observable'],degree=10,
                    endpoint_Gram_PSD=native.get('endpoint_Gram_PSD',False),
                    exact_initial_energy_replay=initial_audit,
                    full_native_PSD_blocks=len(checks),original_unscaled_equations=len(eq['rows']),
                    original_stationarity=str(residual),bound=str(bound),bound_copy_error=str(drift),
                    numerical_dual_pullback_passed=bool(passed),strict_algebraic_certificate=False,
                    primal_optimality_verified_on_reduced_model=old['numerical_optimality_audit_passed'],
                    full_native_primal_optimality_verified=False,blocks=checks)
        (solve/side/'full-source-audit.json').write_text(json.dumps(result,indent=2))
        savegz(solve/side/'full-source-dual.json.gz',dict(matrices=native_multipliers,
                    native_equality_multipliers=[str(v) for v in coeff],report=result))
        reports[side]={k:v for k,v in result.items() if k!='blocks'}
        print(json.dumps(reports[side]),flush=True)
        assert passed, 'Full native dual audit failed; preserve results for refinement'
    (full/'full-source-audits.json').write_text(json.dumps(reports,indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
