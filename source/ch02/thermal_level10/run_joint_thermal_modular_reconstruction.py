"""Reconstruct joint high-moment elimination maps from the sealed triangular inputs."""

import argparse
import json
from pathlib import Path

import gmpy2

import higher_exact_component as exact
import modular_c_backsolve as modular
from replay_c_closed_cyclic import load, save


ROOT = Path(__file__).resolve().parent
WORK = ROOT / 'high-scalar-adjoint-exact/joint-high-projection-input'
SOURCE = WORK / 'component-rows/manifest.json'
TRIANGLES = WORK / 'modular-triangles'
DESTINATION = WORK / 'modular-reconstruction'


def publish_map(path, mapping):
    temporary = path.with_suffix('.tmp')
    with temporary.open('w') as stream:
        for pivot, (high, rhs) in sorted(mapping.items()):
            document = dict(OriginalHighCoordinate=pivot,
                            HighTerms=[[j, exact.E.encode(value)] for j, value in sorted(high.items())],
                            PolynomialRHS=exact.encode_rhs(rhs))
            stream.write(json.dumps(document, separators=(',', ':')) + '\n')
    temporary.replace(path)


def has_targets(path):
    pivots = {pivot for pivot, _, _ in modular.triangle_from_file(path)}
    return any(rhs or not pivots.issuperset(high)
               for _, high, rhs in modular.triangle_from_file(path))


def reconstruct(number, record, manifest_hash):
    folder = TRIANGLES / ('component-%05d' % number)
    prepare = folder / 'preparation.json'
    prepared = load(prepare)
    plan = folder / 'triangle.json'
    triangle = load(plan)
    basis = folder / 'basis.jsonl'
    residual = folder / 'residuals.jsonl'
    source = Path(record['Path'])
    assert prepared['Passed'] and prepared['InputManifestSHA256'] == manifest_hash
    assert prepared['TriangleProofSHA256'] == exact.hashfile(plan)
    assert prepared['InputSHA256'] == triangle['InputSHA256'] == record['SHA256'] == exact.hashfile(source)
    assert triangle['BasisSHA256'] == exact.hashfile(basis)
    assert triangle['ResidualsSHA256'] == exact.hashfile(residual)
    assert triangle['Pivots'] == prepared['HighRank']
    destination = DESTINATION / ('component-%05d' % number)
    destination.mkdir(exist_ok=True)
    receipt = destination / 'reconstruction.json'
    if receipt.is_file():
        result = load(receipt)
        assert result['Passed'] and result['PreparationSHA256'] == exact.hashfile(prepare)
        assert result['ResidualsSHA256'] == triangle['ResidualsSHA256']
        return result

    def progress(stage, **facts):
        print(json.dumps(dict(Stage=stage, Component=number, **facts)), flush=True)

    targets_exist = has_targets(basis)
    if prepared['RationalGradingCompatible'] and targets_exist:
        result = modular.run_graded(basis, destination / 'columns', progress,
                                    0, 0, 32, (source, residual))
        assert not result['OriginalRowsAuditPending'] and result['Offset'] == 0
        assert result['Columns'] == result['TotalColumns']
        metadata = dict(Mode='graded-modular-reconstruction', ColumnBatches=len(result['Batches']),
            Columns=result['TotalColumns'],
            ColumnProofSHA256=exact.hashfile(destination / 'columns/result.json'))
    else:
        audit = modular.audit_forward_rows(basis, source, residual, progress)
        if targets_exist:
            rows = {pivot: (high, rhs) for pivot, high, rhs in modular.triangle_from_file(basis)}
            mapping, facts = modular.produce_map(rows, progress)
            assert facts['HeldOutPrime'] not in facts['ReconstructionPrimes']
            for high, rhs in rows.values():
                remaining, reconstructed = exact.substitute(high, rhs, mapping)
                assert not remaining and not reconstructed
            metadata = dict(Mode='algebraic-modular-reconstruction', **facts)
        else:
            mapping = {pivot: ({}, {}) for pivot, _, _ in modular.triangle_from_file(basis)}
            metadata = dict(Mode='exact-homogeneous-triangle', NoNonzeroTargets=True)
        path = destination / 'map.jsonl'
        publish_map(path, mapping)
        result = dict(Pivots=len(mapping), **audit)
        metadata.update(MapPath=str(path), MapSHA256=exact.hashfile(path))

    assert result['OriginalPolynomialRowsReplayedExactly'] and result['ExactComposedReplay']
    assert result['Rows'] == record['Rows'] and result['Pivots'] == prepared['HighRank']
    assert result['OriginalRowsSHA256'] == record['SHA256']
    assert result['ResidualsSHA256'] == triangle['ResidualsSHA256']
    certified = dict(Passed=True, Component=number, InputManifestSHA256=manifest_hash,
        PreparationSHA256=exact.hashfile(prepare), OriginalRowsSHA256=record['SHA256'],
        OriginalPolynomialRowsReplayedExactly=True, Rows=record['Rows'], HighRank=prepared['HighRank'],
        ResidualsPath=str(residual), ResidualsSHA256=result['ResidualsSHA256'],
        RowsWithNonlinearProducts=result['RowsWithNonlinearProducts'],
        EqualityScaling=False, FullHighStationarityVerified=False, **metadata)
    save(receipt, certified)
    progress('joint-component-reconstruction-complete', Rows=certified['Rows'],
             Rank=certified['HighRank'], NonlinearRows=certified['RowsWithNonlinearProducts'])
    return certified


def main(plan):
    exact.E.Q = gmpy2.mpq
    exact.E.ONE = {1: gmpy2.mpq(1)}
    specs = load(SOURCE)
    task = load(plan)
    digest = exact.hashfile(SOURCE)
    assert specs['Passed'] and task['InputManifestSHA256'] == digest
    assert specs['NoDroppedPolynomialEquations'] and not specs['EqualityScaling']
    components = specs['Components']
    requested = task['Components']
    assert len(requested) == len(set(requested))
    assert all(0 <= j < len(components) and components[j]['Component'] == j for j in requested)
    DESTINATION.mkdir(exist_ok=True)
    records = [reconstruct(j, components[j], digest) for j in requested]
    save(plan.parent / 'result.json', dict(Passed=True, InputManifestSHA256=digest, Records=records))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('plan', type=Path)
    main(parser.parse_args().plan)
