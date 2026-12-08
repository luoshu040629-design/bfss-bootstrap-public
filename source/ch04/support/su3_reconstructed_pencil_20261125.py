"""Compile reconstructed forms to a normalized pencil without applying Ward assumptions.

This certifies the coordinate bookkeeping of the supplied reconstructed coefficients.
It does not turn held-out-prime checks into an exact operator-identity proof.
"""
import datetime
import gzip
import hashlib
import json
import os
import pickle
from fractions import Fraction as F
from pathlib import Path

ZERO = (F(0), F(0))
ONE = (F(1), F(0))


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for data in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(data)
    return h.hexdigest()


def save_json(path, value):
    temporary = path.with_name(path.name + '.%d.tmp' % os.getpid())
    temporary.write_text(json.dumps(value, indent=2))
    temporary.replace(path)


def read_pickle(path):
    with gzip.open(path, 'rb') as stream:
        return pickle.load(stream)


def sparse_rows(coefficients, count, rank):
    result = [{} for _ in range(count)]
    for (i, j), value in coefficients.items():
        assert 0 <= i < count and 0 <= j < rank, 'coefficient index out of range'
        value = tuple(map(F, value))
        assert len(value) == 2
        if value != ZERO:
            result[i][j] = value
    return result


def compile_pencil(inventory, rank_doc, manifest, rows, observable_names, observable_rows):
    """Normalize <1>=1 exactly and retain every other coordinate, including Ward forms."""
    assert inventory['Signature'] == rank_doc['Signature']
    labels, pivots = inventory['Labels'], rank_doc['Pivots']
    rank = rank_doc['Rank']
    assert len(rows) == 2 * len(labels) and len(pivots) == rank
    assert pivots == sorted(set(pivots))
    for col, row in enumerate(pivots):
        assert rows[row] == {col: ONE}, 'pivot back-map is not the identity'
    identity_row = 2 * inventory['IdentityForm']
    assert labels[identity_row // 2]['Kind'] == 'one'
    assert identity_row in pivots and not rows[identity_row + 1]
    identity_col = pivots.index(identity_row)
    free = [c for c in range(rank) if c != identity_col]
    free_index = {old: new for new, old in enumerate(free)}

    def affine(row):
        constant = row.get(identity_col, ZERO)
        terms = [(free_index[c], q) for c, q in sorted(row.items()) if c != identity_col]
        restored = {free[c]: q for c, q in terms}
        if constant != ZERO:
            restored[identity_col] = constant
        assert restored == row, 'normalization lost a coefficient'
        return constant, terms

    normalized = [affine(row) for row in rows]
    by_frame = {}
    weights_by_frame = {}
    ward = []
    for i, label in enumerate(labels):
        if label['Kind'] == 'entry':
            weight = tuple(label['Weight'])
            assert weights_by_frame.setdefault(label['Frame'], weight) == weight
            by_frame.setdefault(label['Frame'], []).append(
                (label['I'], label['J'], normalized[2 * i], normalized[2 * i + 1]))
        elif label['Kind'] == 'ward':
            ward.append(dict(FormIndex=i, Label=label, Re=normalized[2 * i],
                             Im=normalized[2 * i + 1], Applied=False))
        else:
            assert label['Kind'] == 'one' and i == inventory['IdentityForm']
    assert len(ward) == inventory['WardForms']
    assert len(by_frame) == inventory['GramBlocks'] == len(manifest['tasks'])
    blocks = []
    for task in manifest['tasks']:
        frame, order = task['frame_id'], task['order']
        assert weights_by_frame[frame] == tuple(task['weight'])
        names = [t['id'] + '-v%d' % j for t in task['basis_tasks']
                 if list(t['weight']) == list(task['weight']) for j in range(t['multiplicity'])]
        assert len(names) == order
        entries = by_frame[frame]
        assert [(i, j) for i, j, _, _ in entries] == [(i, j) for i in range(order) for j in range(i, order)]
        for i, j, re, im in entries:
            if i == j:
                assert im == (ZERO, []), 'imaginary diagonal in a Hermitian pencil'
        blocks.append(dict(Frame=frame, Weight=task['weight'], Rows=names, Entries=entries))
    assert len(observable_rows) == 2 * len(observable_names)
    observables = {}
    for i, name in enumerate(observable_names):
        assert not observable_rows[2 * i + 1], 'observable is not real'
        observables[name] = affine(observable_rows[2 * i])
    return dict(Schema='SU3-reconstructed-pencil-v1', RankSignature=inventory['Signature'],
                OriginalRank=rank, NormalizedDimension=len(free),
                OriginalPivots=pivots, IdentityCoordinate=identity_col,
                FreeOriginalCoordinates=free, NormalizationBackMapExact=True,
                OriginalRealForms=normalized, ProposedWardForms=ward,
                Blocks=blocks, Observables=observables,
                ExactOperatorRelationsProven=False, WardConstraintsApplied=False,
                CommonKernelReductionApplied=False, DomainAdmissionPending=True, SDPReady=False)


def main():
    root = Path(os.environ['SU3_ROOT'])
    stage = root / 'cached-form-reduction-20261124'
    destination = root / 'reconstructed-pencil-20261125'
    destination.mkdir(exist_ok=True)
    save_json(destination / 'current-state.json', dict(Complete=False, SDPReady=False,
              JobID=os.environ.get('SLURM_JOB_ID', 'local')))

    def report(phase, **extra):
        value = dict(JobID=os.environ.get('SLURM_JOB_ID', 'local'),
                     Time=datetime.datetime.now().isoformat(), Phase=phase, SDPReady=False, **extra)
        save_json(destination / 'progress.json', value)
        print(json.dumps(value), flush=True)

    report('checking-current-reconstruction')
    state = json.loads((stage / 'reconstruction-current-state.json').read_text())
    assert state['Accepted'] and state['Status'] == 'current-batch-held-out-verified'
    archive = Path(state['Result'])
    assert digest(archive) == state['SHA256']
    reconstruction = json.loads(archive.read_text())
    inventory = json.loads((stage / 'form-inventory.json').read_text())
    rank_doc = json.loads((stage / 'modular-rank.json').read_text())
    assert reconstruction['Signature'] == state['Signature'] == inventory['Signature'] == rank_doc['Signature']
    assert reconstruction['RationalReconstructionComplete'] and reconstruction['HeldOutPrimeVerified']
    assert reconstruction['PrimeCount'] == state['PrimeCount']
    assert not reconstruction['WardConstraintsApplied']
    rows = []
    for chunk in reconstruction['Chunks']:
        path = Path(chunk['Path'])
        assert digest(path) == chunk['SHA256'] and chunk['BatchID'] == reconstruction['BatchID']
        data = read_pickle(path)
        assert data['Signature'] == inventory['Signature'] and data['BatchID'] == reconstruction['BatchID']
        assert data['RowStart'] == chunk['RowStart'] == len(rows)
        assert data['RowStop'] == chunk['RowStop'] and data['RowStop'] > len(rows)
        rows.extend(sparse_rows(data['Coefficients'], data['RowStop'] - data['RowStart'], rank_doc['Rank']))
    assert len(rows) == reconstruction['RealForms']
    observable_stage = root / 'observable-coordinate-map-20261125'
    observable_summary = json.loads((observable_stage / 'summary.json').read_text())
    assert observable_summary['Complete'] and observable_summary['HeldOutPrimeVerified']
    assert observable_summary['RankSignature'] == inventory['Signature']
    assert observable_summary['PrimeCount'] == reconstruction['PrimeCount']
    observable_path = observable_stage / 'reconstructed-map.pkl.gz'
    assert digest(observable_path) == observable_summary['MapSHA256']
    observable = read_pickle(observable_path)
    assert observable['RankSignature'] == inventory['Signature'] and observable['Pivots'] == rank_doc['Pivots']
    assert observable['Names'] == observable_summary['Names']
    observable_rows = sparse_rows(observable['Coefficients'], 2 * len(observable['Names']), rank_doc['Rank'])
    manifest_path = root / 'partial146-modular-stage/manifest.json'
    manifest = json.loads(manifest_path.read_text())
    expected_signature = hashlib.sha256(json.dumps(dict(Labels=inventory['Labels'], Inputs=inventory['Inputs'],
        ManifestSHA256=digest(manifest_path)), sort_keys=True).encode()).hexdigest()
    assert expected_signature == inventory['Signature'], 'manifest changed after projection'
    report('compiling-exact-coordinate-back-map', Rank=rank_doc['Rank'])
    pencil = compile_pencil(inventory, rank_doc, manifest, rows, observable['Names'], observable_rows)
    pencil['PlottingMap'] = observable_summary['PlottingMap']
    pencil['Provenance'] = dict(ReconstructionArchive=str(archive), ReconstructionSHA256=digest(archive),
        ReconstructionBatchID=reconstruction['BatchID'],
        ObservableMapSHA256=digest(observable_path), ManifestSHA256=digest(manifest_path),
        CompilerSHA256=digest(Path(__file__)), Scope='coordinate bookkeeping of reconstructed coefficients')
    path = destination / 'normalized-pencil.pkl.gz'
    temporary = path.with_name(path.name + '.%d.tmp' % os.getpid())
    with gzip.open(temporary, 'wb') as stream:
        pickle.dump(pencil, stream, protocol=4)
    temporary.replace(path)
    assert read_pickle(path) == pencil
    summary = {k: pencil[k] for k in ('Schema', 'RankSignature', 'OriginalRank', 'NormalizedDimension',
        'NormalizationBackMapExact', 'ExactOperatorRelationsProven', 'WardConstraintsApplied',
        'CommonKernelReductionApplied', 'DomainAdmissionPending', 'SDPReady')}
    summary.update(Complete=True, Blocks=len(pencil['Blocks']), Rows=sum(len(b['Rows']) for b in pencil['Blocks']),
        ProposedWardForms=len(pencil['ProposedWardForms']), Artifact=str(path), SHA256=digest(path),
        Next='admit Ward constraints and verify their elimination, then prove common kernels')
    save_json(destination / 'summary.json', summary)
    save_json(destination / 'current-state.json', dict(Complete=True, SDPReady=False,
        RankSignature=inventory['Signature'], ReconstructionBatchID=reconstruction['BatchID'],
        Artifact=str(path), SHA256=digest(path)))
    report('normalized-pencil-written', Blocks=summary['Blocks'], NormalizedDimension=summary['NormalizedDimension'])


if __name__ == '__main__':
    main()
