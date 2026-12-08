"""Exact BFSS energy-density objectives in the existing source convention."""
import json
from close_exact_dynamics import dec, enc, readgz, substitute
from fermionic_kinematics import HERE, ONE, Q2, plus, read


def energy_rows(closed):
    vector = next(b for b in closed['trajectory_abc'] if b['ops'][:2] == [['X'], ['P']])
    pp = dec(vector['ABC'][len(vector['ops']) + 1][0][0])
    anti = next(b for b in closed['trajectory_abc'] if b['irrep'] == [0, 1, 0, 0])
    i = anti['ops'].index(['X', 'X'])
    norm = dec(anti['ABC'][i * len(anti['ops']) + i][0][0])
    return {'kinetic': {j: Q2('9/2') * v for j, v in pp.items()},
            'potential': {j: Q2(18) * v for j, v in norm.items()}}


def main():
    closed = readgz(HERE / 'closed-dynamics/source-and-closure.json.gz')
    ref = readgz(HERE / 'thermal-boundary/maps.json.gz')
    case = read(HERE / 'ungauged-case.json')
    assert case['reference_radius'] == '3707/9000'
    assert case['dilation'] == '21/20'
    assert case['reference_EEB_only'] and not case['initial_E_and_F2_used_as_constraints']
    rows = energy_rows(closed)
    thermal = list(map(dec, ref['thermal']))
    squeezed = list(map(dec, ref['squeezed']))
    a = Q2(case['dilation'])
    scales = {'kinetic': ONE / (a*a), 'potential': a*a*a*a}
    for name, row in rows.items():
        assert substitute(row, squeezed) == {j: scales[name] * v for j, v in substitute(row, thermal).items()}
    independent = False
    source = HERE / 'above-cutoff/source.json.gz'
    if source.exists():
        from fermionic_kinematics import frozen, smoment
        full = readgz(source)
        labels = {frozen(label): i for i, label in enumerate(full['labels'])}
        where = {j: i for i, j in enumerate(closed['registry'])}
        km = readgz(HERE / 'above-cutoff/kinematic-map.json.gz')
        def obs(word, channel):
            return {where[j] if j < len(labels) else -1: v for j, v in dec(km[labels[smoment(tuple(word), channel), 'Re']]).items()}
        assert rows['kinetic'] == {j: Q2('-9/2')*v for j,v in obs('PP', 0).items()}
        v = {}
        plus(v, obs('XXXX', 0), Q2(36))
        plus(v, obs('XXXX', 1), Q2(-36))
        assert rows['potential'] == v
        independent = True
    lane_config=HERE/'lane-config.json'
    fixed=read(lane_config).get('fixed_initial_energy',False) if lane_config.exists() else False
    result = dict(exact_field='Q(sqrt(2))', positive_Gram_normalization=True,
                  independent_trace_normalization_replayed=independent,
                  squeeze_homogeneity_replayed=True, initial_energy_fixed=fixed,
                  h=closed['h'], l=closed['l'], observables={k: enc(v) for k,v in rows.items()},
                  definitions={'kinetic': 'K=<Tr sum_i P_i^2>/(2N), physical velocity P_i=dX_i/dt',
                               'potential': 'V=-<Tr sum_ij [X_i,X_j]^2>/(4N)',
                               'units': 'lambda=1; energy densities H_K/N^2 and H_B/N^2'})
    (HERE / 'energy-observable-audit.json').write_text(json.dumps(result, indent=2))
    print(json.dumps({k:v for k,v in result.items() if k != 'observables'}), flush=True)


if __name__ == '__main__':
    main()
