"""Run the original symbolic certificate review on a Slurm compute node."""
import concurrent.futures
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
MODEL = Path(os.environ['BFSS_AUDIT_MODEL'])
MANIFEST_PATH = ROOT / 'audit-model-manifest.json'
MANIFEST = json.loads(MANIFEST_PATH.read_text())
MANIFEST_SHA = hashlib.sha256(MANIFEST_PATH.read_bytes()).hexdigest()
DRIVER_SHA = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def save(path, data):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(data, indent=2))
    temporary.replace(path)


def validate_sources():
    with (ROOT / 'source-check.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        checked = ROOT / 'sources-verified.json'
        if checked.exists():
            assert read(checked)['ManifestSHA256'] == MANIFEST_SHA
            return
        for name, digest in MANIFEST['Files'].items():
            assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
        for name, digest in MANIFEST['RawTableHashes'].items():
            assert hashlib.sha256((MODEL / name).read_bytes()).hexdigest() == digest, name
        for name in ('variable-names-L8.json', 'static-dual-layout-L8.json'):
            assert read(MODEL / name) == read(ROOT / name), name
        save(checked, {'Passed': True, 'ManifestSHA256': MANIFEST_SHA})


def setup_point(key, pilot):
    point = ROOT / 'pilot' if pilot else ROOT / 'points' / key
    point.mkdir(parents=True, exist_ok=True)
    files = ['static-numeric-L8.json', 'equalities-L8.json', 'layout-L8.json',
             'nested-affine-reduction.npz', 'terminal-lift-real.npz', 'terminal-lift-imag.npz',
             'compact-model.npz', 'numeric-blocks']
    for part in ('real', 'imag'):
        for sign in (1, -1):
            files.extend([f'numeric-L8-{part}-sign{sign}.json', f'compact-{part}-{sign}.npz'])
    for name in files:
        target = point / name
        if not target.exists():
            target.symlink_to(MODEL / name)
    for name in MANIFEST['Files']:
        if name.startswith('dynamic-block-') or name.endswith('-complete-eeb-primal.wl') or name in ('variable-names-L8.json', 'static-dual-layout-L8.json'):
            target = point / name
            if not target.exists():
                target.symlink_to(ROOT / name)
    for name in ('replay_realtime.wls', 'audit_raw_identity.py', 'refine_certificate.py', 'repair_cones.py', 'compact.py'):
        target = point / name
        if not target.exists():
            shutil.copyfile(ROOT / name, target)
    if not (point / 'prepare.py').exists():
        shutil.copyfile(ROOT / 'portable_prepare.py', point / 'prepare.py')
    for name in ('solve_realtime_full.py', 'solve_realtime_manual_dual.py', 'manual_dual.py'):
        if not (point / name).exists():
            shutil.copyfile(MODEL / name, point / name)
    if not pilot:
        for cache in (ROOT / 'pilot').glob('identity-svd-component-*.npz'):
            target = point / cache.name
            if not target.exists():
                target.symlink_to(cache)
    original = point / 'original-candidate'
    original.mkdir(exist_ok=True)
    for suffix in ('-result.json', '-certificate.npz'):
        target = point / (key + suffix)
        source = ROOT / ('pilot-result.json' if suffix == '-result.json' else 'pilot-certificate.npz') if pilot else MODEL / (key + suffix)
        if not target.exists():
            shutil.copyfile(source, target)
        archived = original / target.name
        if not archived.exists():
            shutil.copyfile(source, archived)
    return point


def execute(point, name, arguments, environment=None):
    save(point / 'progress.json', {'Stage': name, 'At': time.time(), 'JobID': os.environ.get('SLURM_JOB_ID')})
    with (point / (name + '.log')).open('w') as stream:
        result = subprocess.run(arguments, cwd=point, env=environment,
                                stdout=stream, stderr=subprocess.STDOUT, timeout=1200)
    return result.returncode


def wolfram_command(point):
    script = str(point / 'replay_realtime.wls')
    candidates = [shutil.which('wolframscript'),
                  '/apps/soft/mathemetica/Wolfram/Mathematica/13.3/Executables/wolframscript']
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            return [candidate, '-file', script]
    for candidate in ['/apps/soft/mathemetica/Wolfram/Mathematica/13.3/Executables/WolframKernel',
                      '/apps/soft/mathemetica/Wolfram/Mathematica/13.3/SystemFiles/Kernel/Binaries/Linux-x86-64/WolframKernel']:
        if Path(candidate).is_file():
            return [candidate, '-script', script]
    raise RuntimeError('Wolfram executable unavailable')


def review(point, key, label):
    row = read(point / (key + '-result.json'))
    if not row.get('Passed'):
        code = execute(point, label + '-refine', [sys.executable, str(point / 'refine_certificate.py'), '--key', key])
        if code:
            return False
    code = execute(point, label + '-identity', [sys.executable, str(point / 'audit_raw_identity.py'), '--key', key])
    if code:
        return False
    environment = dict(os.environ, BFSS_AUDIT_KEY=key)
    code = execute(point, label + '-symbolic', wolfram_command(point), environment)
    path = point / (key + '-independent-wl-audit.json')
    if not path.exists():
        raise RuntimeError('Symbolic replay produced no audit. Inspect ' + str(point / (label + '-symbolic.log')))
    audit = read(path)
    row = read(point / (key + '-result.json'))
    digest = hashlib.sha256((point / (key + '-certificate.npz')).read_bytes()).hexdigest()
    return bool(code == 0 and audit['Passed'] and row['Passed'] and audit['CertificateSHA256'] == digest
                and audit['OriginalTerminalEqualityResidual'] <= 1e-8
                and audit['OriginalStaticIdentityCoefficientResidual'] <= 1e-8
                and audit['MaximumPSDViolation'] < 1e-7 and audit['PSDCount'] == 189)


def solve_one(entry, pilot=False):
    t, part, sign = entry
    key = f'{part}-sign{sign}-t{t}'
    point = setup_point(key, pilot)
    with (point / 'review.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        reports = ROOT / 'reports'
        reports.mkdir(exist_ok=True)
        report_path = ROOT / 'pilot-report.json' if pilot else reports / (key + '.json')
        if report_path.exists() and read(report_path).get('Passed'):
            return True
        try:
            passed = review(point, key, 'original')
            objectives = []
            for attempt in range(7 if not pilot and not passed else 0):
                row = read(point / (key + '-result.json'))
                objectives.append(sign * 9 * row['Bound'])
                archived = point / 'attempts' / ('before-resolve-' + str(attempt))
                archived.mkdir(parents=True, exist_ok=True)
                for suffix in ('-certificate.npz', '-result.json', '-independent-wl-audit.json'):
                    source = point / (key + suffix)
                    if source.exists():
                        shutil.copyfile(source, archived / source.name)
                script = 'solve_realtime_manual_dual.py' if attempt == 1 else 'solve_realtime_full.py'
                arguments = [sys.executable, str(point / script), '--time', str(t), '--part', part,
                             '--sign', str(sign), '--seconds', '600']
                if attempt < 2:
                    arguments += ['--form', 'free']
                else:
                    slack = [1e-5, 1e-4, .001, .005, .02][attempt - 2]
                    arguments += ['--fixed-ell', str(min(objectives) - 9 * slack)]
                execute(point, 'resolve-' + str(attempt), arguments)
                passed = review(point, key, 'retry-' + str(attempt))
                if passed:
                    break
            audit_path = point / (key + '-independent-wl-audit.json')
            audit = read(audit_path) if audit_path.exists() else {}
            row = read(point / (key + '-result.json'))
            report = dict(audit, Key=key, Time=t, Component=part, Sign=sign,
                          Passed=passed, Bound=row.get('Bound'),
                          OriginalEqualityResidual=row.get('OriginalEqualityResidual'),
                          SourceManifestSHA256=MANIFEST_SHA, AuditDriverSHA256=DRIVER_SHA,
                          CertificatePath=str(point / (key + '-certificate.npz')),
                          SourceCertificateSHA256=hashlib.sha256((point / 'original-candidate' / (key + '-certificate.npz')).read_bytes()).hexdigest(),
                          NativeCandidatePassedAfterCorrection=bool(row.get('Passed')),
                          JobID=os.environ.get('SLURM_JOB_ID'), CompletedAt=time.time())
            if pilot:
                expected = MANIFEST['PilotAudit']
                report['PilotComparisonPassed'] = bool(passed
                    and report['CertificateSHA256'] == expected['CertificateSHA256']
                    and abs(report['Bound'] - expected['Bound']) <= 1e-12
                    and abs(report['MaximumPSDViolation'] - expected['MaximumPSDViolation']) <= 1e-10)
                report['Passed'] = report['PilotComparisonPassed']
            save(report_path, report)
            save(point / 'progress.json', {'Stage': 'finished', 'Passed': report['Passed'], 'At': time.time()})
            return report['Passed']
        except Exception as error:
            save(report_path, {'Key': key, 'Passed': False, 'Error': str(error),
                               'Type': type(error).__name__, 'PointDirectory': str(point),
                               'SourceManifestSHA256': MANIFEST_SHA, 'AuditDriverSHA256': DRIVER_SHA})
            raise


if __name__ == '__main__':
    validate_sources()
    if '--pilot' in sys.argv:
        row = read(ROOT / 'pilot-result.json')
        success = solve_one([row['Time'], row['Component'], row['Sign']], pilot=True)
    else:
        assert read(ROOT / 'pilot-report.json').get('PilotComparisonPassed')
        groups = read(ROOT / 'review-groups.json')
        entries = groups[int(os.environ['SLURM_ARRAY_TASK_ID'])]
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(4, len(entries))) as pool:
            success = all(list(pool.map(solve_one, entries)))
    raise SystemExit(0 if success else 2)
