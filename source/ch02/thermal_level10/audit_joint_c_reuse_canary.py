"""Replay selected frozen C definition rows through the closed high-word maps."""

from itertools import islice
import json
from pathlib import Path

import higher_exact_component as exact
from verified_high_map_reader import VerifiedHighMap


ROOT = Path(__file__).resolve().parent


def load(path):
    return json.loads(path.read_text())


def relocate_c_coordinates(poly, retained, old_c_start, new_c_start):
    remapped = {}
    for (power, factors), coefficient in poly.items():
        assert all(j <= retained or old_c_start < j <= old_c_start + 36917 for j in factors)
        renamed = tuple(j if j <= retained else new_c_start + j - old_c_start for j in factors)
        remapped[power, renamed] = coefficient
    assert len(remapped) == len(poly)
    return remapped


def main():
    c_dir = ROOT / 'thermal-c-projection'
    c_proof = load(ROOT / 'thermal-c-modular-backsolve/result.json')
    catalog_path = c_dir / 'C-coordinate-catalog.json'
    manifest_path = c_dir / 'manifest.json'
    assert c_proof['Passed'] and c_proof['AllOriginalDefinitionRowsReplayedExactly']
    assert c_proof['CCoordinateCatalogSHA256'] == exact.hashfile(catalog_path)
    assert c_proof['ManifestSHA256'] == exact.hashfile(manifest_path)
    catalog = load(catalog_path)
    high_catalog = load(ROOT / 'higher-cyclic-closed-polynomial/catalog-result.json')
    assert high_catalog['Passed'] and high_catalog['PreviousCoordinatePrefixPreservedExactly']
    old_start = catalog['OriginalMomentRealCoordinateCount']
    new_start = 2 * high_catalog['ExtendedComplexCoordinates']
    retained = 2 * high_catalog['OriginalComplexCoordinates']
    assert retained < old_start < new_start

    rows = []
    selected = load(manifest_path)['Components'][:6]
    with VerifiedHighMap(ROOT, 'higher-cyclic-closed-elimination') as index:
        for source in selected:
            assert source['SHA256'] == exact.hashfile(source['Path'])
            for original, high, rhs in islice(exact.read_rows(source['Path']), 8):
                assert all(retained < j <= old_start for j in high)
                previous = relocate_c_coordinates(rhs, retained, old_start, new_start)
                left, right = index.substitute(high, previous)
                assert all(retained < j <= new_start for j in left)
                assert all(all(j <= retained or new_start < j <= new_start + 36917 for j in factors)
                           for _, factors in right)
                rows.append(dict(TaskID=original['TaskID'], Part=original['Component'],
                    OldHighTerms=len(high), ReplayedHighTerms=len(left),
                    NonlinearLowProducts=sum(len(factors) > 1 for _, factors in right)))
        certificate = index.certificate['IndexSHA256']
    assert len(rows) == 48
    result = dict(Passed=True, CanaryOnly=True, Rows=len(rows),
        RowsWithNonlinearLowProducts=sum(bool(row['NonlinearLowProducts']) for row in rows),
        OriginalHighTerms=sum(row['OldHighTerms'] for row in rows),
        ReplayedHighTerms=sum(row['ReplayedHighTerms'] for row in rows),
        OldCIndexStart=old_start, RelocatedCIndexStart=new_start,
        AllOriginalCEntriesReused=True, EqualityScaling=False,
        FullHighStationarityVerified=False, VerifiedMapIndexSHA256=certificate,
        Details=rows)
    target = ROOT / 'high-scalar-adjoint-exact/joint-c-projection-canary.json'
    tmp = target.with_suffix('.tmp')
    tmp.write_text(json.dumps(result, sort_keys=True))
    tmp.replace(target)
    print(json.dumps({key: value for key, value in result.items() if key != 'Details'}),
          flush=True)


if __name__ == '__main__':
    import gmpy2

    exact.E.Q = gmpy2.mpq
    exact.E.ONE = {1: gmpy2.mpq(1)}
    main()
