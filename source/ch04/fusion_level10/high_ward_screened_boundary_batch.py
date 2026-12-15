"""Whole-source batches with certified RHS screening before adaptive CRT."""
try:
    from .high_ward_crt_projection import InverseCache
    from .high_ward_modular_left import ModularBoundaryFactory
    from .high_ward_modular_boundary_batch import parallel_values
    from .high_ward_screened_projection import project_batch_screened
except ImportError:
    from high_ward_crt_projection import InverseCache
    from high_ward_modular_left import ModularBoundaryFactory
    from high_ward_modular_boundary_batch import parallel_values
    from high_ward_screened_projection import project_batch_screened


def project(function, states, workers, progress, known_exact=None, exact_rhs_reuse=False):
    probes = list(dict.fromkeys(m for s in states for m in s['Probes']))
    all_targets = list(dict.fromkeys(m for s in states for m in s['Probes'] + s['Extra']))
    count = len(function.selected)
    assert count == function.left['ExpectedRows'] * function.right['ExpectedRows']
    exact_values = dict(known_exact or {})
    factories = {tuple(range(count)): ModularBoundaryFactory(function)}
    reuse = None
    if exact_rhs_reuse:
        try:from .high_ward_exact_rhs_cache import ExactRHSReuse
        except ImportError:from high_ward_exact_rhs_cache import ExactRHSReuse
        reuse = ExactRHSReuse(function,states,workers,progress,known_exact)

    def columns(values, number):
        return [[[values[mon][i] for mon in state['Probes']] for i in range(number)]
                for state in states]

    def provider(field, selected=None):
        if reuse is not None:return reuse.modular(field,selected)
        key = tuple(range(count)) if selected is None else tuple(selected)
        if key not in factories:
            options={name:getattr(function,name) for name in ['select_rows','probe_lookup','typed_coefficients'] if hasattr(function,name)}
            subset = type(function)(function.E, [function.selected[i] for i in key], function.grade,**options)
            factories[key] = ModularBoundaryFactory(subset)
        modular = factories[key](field)
        try:
            values = parallel_values(modular, probes, workers, progress,
                                     'evaluating-screened-source-coefficients-in-four-embeddings')
        finally:
            modular.O.clear()
        return columns(values, len(key))

    def exact_provider():
        if reuse is not None:return reuse.exact()
        missing = [m for m in all_targets if m not in exact_values]
        if missing:
            exact_values.update(parallel_values(function, missing, workers, progress,
                                                'exact-all-source-column-and-holdout-replay'))
        return columns(exact_values, count)

    solutions, proof = project_batch_screened(
        [s['Matrix'] for s in states], provider, exact_provider, function.Q,
        subset_provider=provider, cache=InverseCache(), progress=progress)
    if reuse is not None:
        exact_values.update(reuse.values);proof['ExactRHSReuse']=reuse.proof
    proof.update(SharedSweepAcrossTargetGrades=True, Products=count, Workers=workers,
                 UniqueModularProbes=len(probes), UniqueExactProbes=len(all_targets),
                 ExtraHoldoutProbesOnlyEvaluatedExactly=True,
                 HeavyRecursiveRowArithmeticModular=True, CanonicalQuantumContactsRetained=True,
                 ExactCoefficientCertificateRequired=True, AcrossChannelSubsetEvaluation=True)
    return exact_values, solutions, proof
