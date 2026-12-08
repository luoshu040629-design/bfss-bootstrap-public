"""Reuse the frozen thermal C entries and incorporate the audited cyclic closure."""

import argparse
import gzip
from itertools import islice
import json
from pathlib import Path

import higher_exact_component as exact
from audit_joint_c_reuse_canary import relocate_c_coordinates
from verified_high_map_reader import VerifiedHighMap


ROOT = Path(__file__).resolve().parent
BATCH_ROWS = 128


def load(path):
    return json.loads(path.read_text())


def save(path, value):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, sort_keys=True))
    temporary.replace(path)


def sources(include_low):
    original = ROOT / 'thermal-c-projection'
    c_proof_path = ROOT / 'thermal-c-modular-backsolve/result.json'
    c_proof = load(c_proof_path)
    manifest_path = original / 'manifest.json'
    catalog_path = original / 'C-coordinate-catalog.json'
    assert c_proof['Passed'] and c_proof['AllOriginalDefinitionRowsReplayedExactly']
    assert c_proof['ManifestSHA256'] == exact.hashfile(manifest_path)
    assert c_proof['CCoordinateCatalogSHA256'] == exact.hashfile(catalog_path)
    manifest = load(manifest_path)
    source = {row['Component']: row for row in manifest['Components']}
    if include_low:
        low = original / 'low-and-C-polynomial-residuals.jsonl'
        source[-1] = dict(Path=str(low), Rows=manifest['LowAndCResidualRows'],
                          SHA256=exact.hashfile(low))
    prior = load(catalog_path)
    closed = load(ROOT / 'higher-cyclic-closed-polynomial/catalog-result.json')
    assert closed['Passed'] and closed['PreviousCoordinatePrefixPreservedExactly']
    retained = 2 * closed['OriginalComplexCoordinates']
    old = prior['OriginalMomentRealCoordinateCount']
    new = 2 * closed['ExtendedComplexCoordinates']
    assert retained < old < new
    return source, retained, old, new, exact.hashfile(c_proof_path)


def write_batch(folder, offset, rows, index, retained, old, new, source_hash):
    checkpoint = folder / ('rows-%06d.json' % offset)
    data = folder / ('rows-%06d.jsonl.gz' % offset)
    metadata = dict(SourceSHA256=source_hash, Offset=offset, InputRows=len(rows),
                    IndexSHA256=index.certificate['IndexSHA256'])
    if checkpoint.is_file():
        result = load(checkpoint)
        assert all(result[key] == val for key, val in metadata.items())
        assert result['Passed'] and result['SHA256'] == exact.hashfile(data)
        return result
    nonlinear = 0
    active = set()
    with gzip.open(data.with_suffix('.tmp'), 'wt', compresslevel=1) as stream:
        for i, (document, high, rhs) in enumerate(rows, offset + 1):
            assert all(retained < j <= old for j in high)
            relocated = relocate_c_coordinates(rhs, retained, old, new)
            left, polynomial = index.substitute(high, relocated)
            assert all(retained < j <= new for j in left)
            assert all(all(j <= retained or new < j <= new + 36917 for j in factors)
                       for _, factors in polynomial)
            active.update(left)
            nonlinear += any(len(factors) > 1 for _, factors in polynomial)
            output = dict(TaskID=document['TaskID'], OriginalOrdinal=document['OriginalOrdinal'],
                Part=document['Component'], SourceRow=i, HighIndices=sorted(left),
                HighCoefficients=[exact.E.encode(left[j]) for j in sorted(left)],
                PolynomialRHS=exact.encode_rhs(polynomial))
            stream.write(json.dumps(output, separators=(',', ':')) + '\n')
    data.with_suffix('.tmp').replace(data)
    result = dict(Passed=True, Path=str(data), SHA256=exact.hashfile(data),
                  RowsWithNonlinearLowProducts=nonlinear, ActiveHighCoordinates=sorted(active),
                  **metadata)
    save(checkpoint, result)
    return result


def replay_component(folder, number, source, index, retained, old, new, proof):
    folder.mkdir(parents=True, exist_ok=True)
    digest = exact.hashfile(source['Path'])
    assert digest == source['SHA256']
    rows = exact.read_rows(source['Path'])
    results = []
    offset = 0
    while True:
        batch = list(islice(rows, BATCH_ROWS))
        if not batch:
            break
        result = write_batch(folder, offset, batch, index, retained, old, new, digest)
        results.append({k: val for k, val in result.items() if k != 'ActiveHighCoordinates'})
        offset += len(batch)
        print(json.dumps(dict(Stage='C-closed-cyclic-replay', Component=number,
                         Rows=offset, Total=source['Rows'])), flush=True)
    assert offset == source['Rows']
    summary = dict(Passed=True, Component=number, OriginalRows=offset,
        RowsWithNonlinearLowProducts=sum(row['RowsWithNonlinearLowProducts'] for row in results),
        OriginalCProofSHA256=proof, OldCIndexStart=old, RelocatedCIndexStart=new,
        NewPhysicalAdjointEquationsApplied=False, EqualityScaling=False, Records=results)
    save(folder / 'result.json', summary)
    return summary


def main(components):
    source, retained, old, new, proof = sources(-1 in components)
    destination = ROOT / 'high-scalar-adjoint-exact/C-with-closed-cyclicity'
    with VerifiedHighMap(ROOT, 'higher-cyclic-closed-elimination') as index:
        for comp in components:
            folder = destination / ('low-only' if comp < 0 else 'component-%05d' % comp)
            replay_component(folder, comp, source[comp], index, retained, old, new, proof)


if __name__ == '__main__':
    import gmpy2

    exact.E.Q = gmpy2.mpq
    exact.E.ONE = {1: gmpy2.mpq(1)}
    parser = argparse.ArgumentParser()
    parser.add_argument('components', type=int, nargs='+')
    main(parser.parse_args().components)
