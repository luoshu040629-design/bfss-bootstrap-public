"""Run formal Ward elimination and exact common-kernel checks after reconstruction.

No solver is started here. Physical-domain admission and operator-identity
proofs remain visible as outstanding requirements in every output artifact.
"""
import datetime
import fcntl
import gzip
import hashlib
import json
import os
import pickle
import resource
import traceback
from pathlib import Path


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for data in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(data)
    return h.hexdigest()


def save(path, data):
    temporary = path.with_name(path.name + '.%d.tmp' % os.getpid())
    temporary.write_text(json.dumps(data, indent=2))
    temporary.replace(path)


def read_pickle(path):
    with gzip.open(path, 'rb') as stream:
        return pickle.load(stream)


def run(config):
    directory, root = Path(config['Directory']), Path(config['Root'])
    job = os.environ.get('SLURM_JOB_ID', 'local')

    def report(phase, **extra):
        doc = dict(JobID=job, Time=datetime.datetime.now().isoformat(), Phase=phase,
                   PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   SDPReady=False, **extra)
        save(directory / 'progress.json', doc)
        print(json.dumps(doc), flush=True)

    with (directory / 'worker.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        save(directory / 'current-state.json', dict(Complete=False, SDPReady=False, JobID=job))
        try:
            report('verifying-frozen-source-and-input')
            for path, sha in config['SourcePins'].items():
                assert digest(path) == sha, ('source changed', path)
            current = json.loads((root / 'reconstructed-pencil-20261125/current-state.json').read_text())
            crt = json.loads((root / 'cached-form-reduction-20261124/reconstruction-current-state.json').read_text())
            assert current['Complete'] and crt['Accepted']
            assert current['ReconstructionBatchID'] == crt['BatchID']
            assert current['RankSignature'] == crt['Signature'] == config['RankSignature']
            path = Path(current['Artifact'])
            assert digest(path) == current['SHA256']
            pencil = read_pickle(path)
            assert pencil['RankSignature'] == config['RankSignature']
            assert pencil['Provenance']['ReconstructionBatchID'] == crt['BatchID']
            assert len(pencil['Blocks']) == config['ExpectedBlocks']
            from su3_formal_ward_reduction_20261125 import eliminate_formal_ward
            from su3_formal_facial_reduction_20261125 import reduce_formal_pencil
            from su3_full_20261121.vendor.bfss import pairing as Pa
            report('eliminating-formal-Ward-coordinates', OriginalRank=pencil['OriginalRank'])
            formal = eliminate_formal_ward(pencil)
            report('formal-Ward-elimination-proved', EqualityRank=formal['WardEliminationProof']['ExactRank'],
                   Dimension=formal['Dimension'], PhysicalDomainAdmissionProven=False)
            reduced = reduce_formal_pencil(formal, Pa.primes(2),
                                          lambda **extra: report('auditing-common-kernel', **extra))
            reduced['FormalReductionProvenance'] = dict(
                InputArtifact=str(path), InputSHA256=current['SHA256'],
                ReconstructionBatchID=crt['BatchID'], SourcePins=config['SourcePins'],
                JobID=job, OriginalOperatorIdentityProofOutstanding=True,
                PhysicalWardDomainAdmissionOutstanding=True,
            )
            assert not reduced['SDPReady'] and reduced['DomainAdmissionPending']
            output = directory / 'formal-reduced-pencil.pkl.gz'
            temporary = output.with_name(output.name + '.%d.tmp' % os.getpid())
            with gzip.open(temporary, 'wb') as stream:
                pickle.dump(reduced, stream, protocol=4)
            temporary.replace(output)
            assert read_pickle(output) == reduced
            summary = dict(
                Complete=True, JobID=job, RankSignature=config['RankSignature'],
                ReconstructionBatchID=crt['BatchID'], InputSHA256=current['SHA256'],
                Artifact=str(output), SHA256=digest(output),
                OriginalRank=pencil['OriginalRank'], NormalizedDimension=pencil['NormalizedDimension'],
                FormalWardEqualityRank=formal['WardEliminationProof']['ExactRank'],
                FormalReducedDimension=reduced['Dimension'],
                InputBlocks=len(pencil['Blocks']), OutputBlocks=len(reduced['Blocks']),
                InputRows=sum(len(b['Rows']) for b in pencil['Blocks']),
                OutputRows=sum(len(b['Rows']) for b in reduced['Blocks']),
                CommonKernelDirectionsRemoved=sum(p['KernelDimensionExact'] for p in reduced['CommonKernelProofs']),
                AllCoefficientPencilsAudited=True,
                ExactEquivalenceScope='the supplied reconstructed formal coefficient system',
                ExactOperatorRelationsProven=False, PhysicalDomainAdmissionProven=False,
                DomainAdmissionPending=True, SDPReady=False,
            )
            save(directory / 'summary.json', summary)
            save(directory / 'current-state.json', summary)
            report('formal-reduction-complete-admission-pending',
                   Dimension=reduced['Dimension'], Blocks=len(reduced['Blocks']),
                   CommonKernelDirectionsRemoved=summary['CommonKernelDirectionsRemoved'])
        except Exception:
            error = traceback.format_exc()
            save(directory / 'failure.json', dict(JobID=job, Error=error, SDPReady=False))
            report('failed', Error=error)
            raise


if __name__ == '__main__':
    run(json.loads(Path(os.environ['SU3_FORMAL_REDUCTION_CONFIG']).read_text()))
