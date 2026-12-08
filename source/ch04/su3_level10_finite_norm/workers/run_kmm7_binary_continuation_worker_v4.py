"""Resume all native x/X/Y shards with identical rank and block layouts."""
import shutil
import socket
import subprocess
import sys
from finite_form_common_v3 import *
from assemble_kmm7_point_v1 import assemble

L = U / 'k-minmax-seven-v1'
plan = read(Path(os.environ['KMM7_CONTINUATION_PLAN']))
proof = read(Path(plan['ResumeProof']))
model_path = Path(plan['Model'])
model = read(model_path)
folder = Path(plan['SolveFolder'])
os.environ['KMM7_SOLVE_FOLDER'] = str(folder)
logs = folder / 'logs'
checkpoint = folder / 'checkpoint'
rank = int(os.environ['SLURM_PROCID'])
node = int(os.environ['SLURM_NODEID'])
local = int(os.environ['SLURM_LOCALID'])
job = os.environ['SLURM_JOB_ID']
count = plan['Nodes']
admission = int(plan.get('MemoryAdmissionGiB', 144))
assert admission in (112, 128, 144)
if admission == 112:
    assert plan['MaxMemory'] == '48G' and plan['MaxSharedMemory'] == '8G'
    assert plan['VerifiedMemoryReference']['SameDimensionsAndLayout']
    assert plan['VerifiedMemoryReference']['CompletedNativeSteps'] >= 2
assert count in (12, 24) and plan['Ranks'] == count * 16
assert int(os.environ['SLURM_NNODES']) == count
assert int(os.environ['SLURM_NTASKS']) == plan['Ranks']
assert node == rank // 16 and local == rank % 16
assert sha(model_path) == plan['ModelSHA256'] == proof['ModelSHA256']
assert model['Variables'] == 5338 and model['Blocks'] == 348
assert model['TauRemoved'] and model['TraceCapRemoved']
assert model['ObjectiveSign'] == (1 if plan['Phase'] == 'min' else -1)
assert proof['PrecisionBits'] == 512 and proof['Ranks'] == plan['Ranks']
assert proof['Nodes'] == count and proof['ObjectiveUnchanged']
assert sha(checkpoint / 'checkpoint.json') == proof['MetadataSHA256']
assert sha(checkpoint / 'block_timings') == proof['BlockTimingsSHA256']
layout = read(Path(plan['LayoutProofPath']))
assert layout['Passed'] and layout['Orders'] == model['Orders']
assert layout['NodeCount'] == count and layout['Ranks'] == plan['Ranks']
assert sha(Path(plan['LayoutProofPath'])) == proof['LayoutSHA256']
validation = read(L / 'minmax-converter-validation-v1/result.json')
assert validation['Passed']
exe = Path(validation['Executable'])
if rank == 0:
    save(folder / 'ready.json', dict(
        JobID=job, Point=model['Point'], Phase=plan['Phase'],
        Stage=plan['Stage'], Variables=5338, Blocks=348,
        Nodes=count, Ranks=plan['Ranks'], RanksPerNode=16,
        PrecisionBits=512, InputSHA256=plan['ModelSHA256'],
        BinaryCheckpointResume=True, NoRecentering=True,
        PriorCompletedIterations=proof['LastLoggedIteration'],
        MaxIterations=1000, MaxMemory=plan['MaxMemory'],
        MaxSharedMemory=plan['MaxSharedMemory'],
        MemoryAdmissionGiB=admission, RuntimeMemoryGuardGiB=32,
        NumericalBoundCertified=False))
else:
    deadline = time.monotonic() + 180
    while not (folder / 'ready.json').exists():
        assert time.monotonic() < deadline
        time.sleep(.2)

parent = Path('/tmp') / ('bfss-klower-' + str(os.getuid()))
parent.mkdir(mode=0o700, exist_ok=True)
assert parent.stat().st_uid == os.getuid() and not parent.is_symlink()
scratch = parent / job
scratch.mkdir(mode=0o700, exist_ok=True)
assert scratch.resolve().parent == parent.resolve() and not scratch.is_symlink()
source = scratch / ('klower-node%02d.dat-s.gz' % node)
ready = scratch / ('node%02d.ready.json' % node)
if local == 0:
    memory = {k: int(v.split()[0]) * 1024 for k, v in
              (s.split(':', 1) for s in Path('/proc/meminfo').read_text().splitlines())}
    available = memory['MemAvailable'] / 1024**3
    save(logs / ('admission-node%02d.json' % node), dict(
        JobID=job, Node=socket.gethostname(), AvailableGiB=available,
        RequiredGiB=admission, Passed=available >= admission))
    assert available >= admission and sha(exe) == validation['ExecutableSHA256']
    for shard in range(node * 16, (node + 1) * 16):
        name = 'checkpoint_%d_%d' % (proof['Generation'], shard)
        assert sha(checkpoint / name) == proof['Files'][name]
    indices = layout['Nodes'][str(node)]
    expected = sum(Path(model['BlockRecords'][b].get(
        'SharedVariablesPath', model['BlockRecords'][b]['Path'])).stat().st_size
        for b in indices)
    assert shutil.disk_usage(scratch).free > expected + 8 * 1024**3
    info = assemble(model_path, indices, source, exe)
    info.update(JobID=job, Node=socket.gethostname(), InputsHashChecked=True)
    save(logs / ('input-node%02d.json' % node), info)
    save(ready, info)
    subprocess.Popen([
        sys.executable, str(H / 'kmm7_memory_guard_v4.py'),
        '--parent', str(os.getpid()), '--job', job,
        '--output', str(logs / ('memory-node%02d.json' % node)),
        '--folder', str(folder), '--threshold', '32'],
        stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL, start_new_session=True)
else:
    deadline = time.monotonic() + 3600
    while not ready.exists():
        assert time.monotonic() < deadline
        time.sleep(.2)

native_ready = scratch / ('all-inputs-ready-node%02d.json' % node)
if local == 0:
    deadline = time.monotonic() + 3600
    while True:
        checked = []
        for i in range(count):
            path = logs / ('input-node%02d.json' % i)
            if path.exists():
                value = read(path)
                if (value.get('JobID') == job and value.get('InputsHashChecked')
                        and value.get('ModelSHA256') == plan['ModelSHA256']):
                    checked.append(i)
        if len(checked) == count:
            break
        assert time.monotonic() < deadline, 'global input barrier timeout'
        time.sleep(1)
    value = dict(JobID=job, AllNodeInputsReady=True, Nodes=count,
                 ModelSHA256=plan['ModelSHA256'])
    save(logs / ('global-barrier-node%02d.json' % node), value)
    save(native_ready, value)
else:
    deadline = time.monotonic() + 3600
    while not native_ready.exists():
        assert time.monotonic() < deadline
        time.sleep(.2)

runtime = read(F / 'runtime-sandbox-v1.json')
assert runtime['Passed'] and runtime['SameSolverBinary']
if local == 0:
    assert sha(Path(runtime['Path']) / runtime['SolverPath'].lstrip('/')) == runtime['SolverSHA256']
options = [
    'sdpb', '--sdpDir', str(source), '--outDir', str(folder / 'out'),
    '--checkpointDir', str(checkpoint), '--initialCheckpointDir', str(checkpoint),
    '--precision', '512', '--maxIterations', '1000',
    '--dualityGapThreshold', '1e-12', '--primalErrorThreshold', '1e-40',
    '--dualErrorThreshold', '1e-40', '--initialMatrixScalePrimal', '1',
    '--initialMatrixScaleDual', '1', '--maxMemory', plan['MaxMemory'],
    '--maxSharedMemory', plan['MaxSharedMemory'], '--procGranularity', '16',
    '--verbosity', '2', '--writeSolution', 'x,X,Y', '--stepLengthReduction', '.7',
    '--checkpointInterval', '300', '--infeasibleCenteringParameter', '.3']
os.environ['OMPI_MCA_btl'] = 'self,tcp'
os.environ['SINGULARITYENV_OMPI_MCA_btl'] = 'self,tcp'
backing = Path(os.environ['OMPI_MCA_osc_sm_backing_directory'])
assert backing.is_dir()
command = [
    'env', '-u', 'LD_LIBRARY_PATH', '-u', 'LD_PRELOAD', shutil.which('singularity'),
    'exec', '--env', 'OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,OMPI_MCA_btl_tcp_if_include=12.0.0.0/8,OMPI_MCA_oob_tcp_if_include=12.0.0.0/8',
    '--bind', str(R) + ':' + str(R), '--bind', str(scratch) + ':' + str(scratch),
    '--bind', str(backing) + ':' + str(backing), runtime['Path']] + options
os.execvp(command[0], command)
