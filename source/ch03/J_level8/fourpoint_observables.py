"""Non-equilibrium SO(9) four-fermion and dilation-flow objectives."""
import json
from close_exact_dynamics import dec, enc, readgz, substitute
from fermionic_kinematics import HERE, ONE, Q2, plus, read

DEFINITIONS = {
    'fermion9': 'A_(PsiPsi,PsiPsi) in the existing SO(9) vector Gram block; source Clebsch normalization',
    'fermion36': 'A_(PsiPsi,PsiPsi) in the existing SO(9) two-form Gram block; source Clebsch normalization',
    'flow': 'J=<Tr sum_i {X_i,P_i}>/(18N)=(1/2)d[<Tr sum_i X_i^2>/(9N)]/dt',
    'flow2': 'Q_J=<Tr D^2>/N, D=sum_i {X_i,P_i}/18; single-trace equal-time square, not <(Tr D)^2>/N^2',
}


def scale(row, factor):
    return {j:factor*v for j,v in row.items() if factor*v}


def rows(closed):
    blocks = {tuple(b['irrep']): b for b in closed['trajectory_abc']}
    out = {}
    for name, irrep in [('fermion9',(1,0,0,0)),('fermion36',(0,1,0,0))]:
        b=blocks[irrep]; n=len(b['ops']); i=b['ops'].index(['S','S'])
        assert not dec(b['ABC'][i*n+i][0][1])
        out[name]=dec(b['ABC'][i*n+i][0][0])
    b=blocks[(0,0,0,0)]; n=len(b['ops'])
    i=b['ops'].index(['X','P']); j=b['ops'].index(['P','X'])
    # The scalar source operators use P_tilde=-iP and the unnormalized
    # invariant vector contraction. Their symmetric combination is +9iD.
    out['flow']=scale(dec(b['ABC'][i][0][1]),Q2('1/9'))
    square={}
    for u in (i,j):
        for v in (i,j):plus(square,dec(b['ABC'][u*n+v][0][0]),Q2('1/324'))
    out['flow2']=square
    return out


def derivative(row, closed, descriptor):
    h,l=closed['h'],closed['l']
    raw=substitute({j:v for j,v in row.items() if j!=-1},descriptor)
    unresolved={j:v for j,v in raw.items() if j<h+l}
    assert not unresolved, 'The requested observable has an unresolved derivative at this truncation'
    return {j-l if j<h+2*l else -1:v for j,v in raw.items()}


def main():
    closed=readgz(HERE/'closed-dynamics/source-and-closure.json.gz')
    ref=readgz(HERE/'thermal-boundary/maps.json.gz')
    dm=list(map(dec,readgz(HERE/'closed-dynamics/exact-descriptor-map.json.gz')))
    thermal=list(map(dec,ref['thermal'])); squeezed=list(map(dec,ref['squeezed']))
    obs=rows(closed)
    assert derivative(dec(ref['radius']),closed,dm)==scale(obs['flow'],Q2(2))
    assert not substitute(obs['flow'],squeezed)
    deriv={}; unavailable=[]
    for name,row in obs.items():
        raw=substitute({j:v for j,v in row.items() if j!=-1},dm)
        unresolved={j:v for j,v in raw.items() if j<closed['h']+closed['l']}
        if unresolved:
            assert name!='flow', 'The requested J derivative must close exactly'
            unavailable.append(name)
        else:deriv[name]=derivative(row,closed,dm)
    assert 'flow' in deriv
    for row in obs.values():
        assert substitute(row,thermal)==substitute(row,squeezed)
    # Reconstruct all five SS-norm channels from the two independent ones.
    expected={
        (1,0,0,0):('0','1','0'), (0,1,0,0):('0','0','1'),
        (0,0,0,0):('128','-6','-48'),
        (0,0,0,2):('0','1/56','3/14'),
        (0,0,1,0):('0','1/14','5/14'),
    }
    for b in closed['trajectory_abc']:
        key=tuple(b['irrep'])
        if key not in expected:continue
        i=b['ops'].index(['S','S']); n=len(b['ops'])
        c,a,z=map(Q2,expected[key]); row={-1:c} if c else {}
        plus(row,obs['fermion9'],a); plus(row,obs['fermion36'],z)
        assert row==dec(b['ABC'][i*n+i][0][0])
    result=dict(definitions=DEFINITIONS,observables={k:enc(v) for k,v in obs.items()},
                derivatives={k:enc(v) for k,v in deriv.items()},
                initial_rows={k:enc(substitute(v,squeezed)) for k,v in obs.items()},
                complete_observable_derivatives_closed=not unavailable,
                closed_derivative_observables=sorted(deriv), unavailable_derivative_observables=unavailable,exact_Rdot_equals_2J=True,
                all_five_four_fermion_channels_reconstructed=True,
                squeeze_invariant_observables=True,initial_J_exactly_zero=True,
                fermionic_kinematic_triangle='C9 >= 0, C36 >= 0, 6*C9+48*C36 <= 128',
                flow_square_is_single_trace=True,initial_four_point_values_not_fabricated=True,
                state=read(HERE/'ungauged-case.json'),level=read(HERE/'lane-config.json')['level'])
    (HERE/'fourpoint-observable-audit.json').write_text(json.dumps(result,indent=2))
    print(json.dumps({k:v for k,v in result.items() if k not in ('observables','derivatives','initial_rows','state')}),flush=True)


if __name__=='__main__':main()
