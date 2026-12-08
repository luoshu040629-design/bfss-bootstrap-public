import datetime
import fcntl
import json
import os
import socket
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MATH = Path('/apps/soft/mathemetica/Wolfram/Mathematica/13.3/Executables/math')
assert MATH.is_file() and os.access(str(MATH), os.X_OK), 'validated Wolfram runtime is unavailable'
FULL = ROOT.parent / 'largeN-level10-full-core-20261118-v1'
HOST = socket.gethostname()
PID = os.getpid()
JOB = os.environ['SLURM_JOB_ID']
BUDGET = 8
IDENT = JOB + '-' + os.environ.get('SLURM_PROCID', 'batch') + '-' + sys.argv[1].replace('.', '-')


def token(pid):
    try:
        return Path('/proc/{}/stat'.format(pid)).read_text().rsplit(')', 1)[1].split()[19]
    except (OSError, IndexError):
        return None


def save(path, value):
    temp = path.with_name(path.name + '.tmp-' + str(PID))
    temp.write_text(json.dumps(value, indent=2))
    temp.replace(path)


def reserve(acquire):
    path = FULL / 'node-admission' / (HOST + '.json')
    with path.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        rows = [r for r in json.loads(path.read_text() if path.exists() else '[]')
                if r['PID'] != PID and token(r['PID']) == r['StartToken']]
        allowed = True
        if acquire:
            mem = {line.split(':')[0]: int(line.split()[1]) / 2**20
                   for line in Path('/proc/meminfo').read_text().splitlines()
                   if line.startswith(('MemTotal:', 'MemAvailable:'))}
            budget = sum(r['BudgetGiB'] for r in rows)
            allowed = budget + BUDGET <= mem['MemTotal'] - 48 and mem['MemAvailable'] >= BUDGET + 16
            if allowed:
                rows.append(dict(PID=PID, StartToken=token(PID), BudgetGiB=BUDGET,
                                 JobID=JOB, AssemblyAudit=True))
        save(path, rows)
        return allowed


def status(stage, **extra):
    save(ROOT / 'workers' / (IDENT + '.json'), dict(
        Time=datetime.datetime.now().isoformat(), Stage=stage, JobID=JOB,
        PID=PID, StartToken=token(PID), Host=HOST, Script=sys.argv[1], **extra))


try:
    while not reserve(True):
        status('waiting-memory')
        time.sleep(5)
    process = subprocess.Popen([str(MATH), '-script', str(ROOT / sys.argv[1])])
    while True:
        try:
            code = process.wait(timeout=20)
            break
        except subprocess.TimeoutExpired:
            status('running', KernelPID=process.pid)
    status('finished', ExitCode=code)
    sys.exit(code)
finally:
    reserve(False)
