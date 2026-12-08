"""Extend both original and radius/momentum adjusted Gaussian ensembles."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]=os.environ.get('BFSS_BLAS_THREADS','1')
import argparse
import ctypes
import json
import time
from pathlib import Path
import numpy as np
from gaussian_bfss import GaussianBFSS, ROOT
KEYS=('energy_relative_drift','symplectic_residual','fermion_purity_residual')

OUT=Path('D:/CodexRuns/bfss-gaussian-largerN-20261016')


def peak_memory():
    class Counters(ctypes.Structure):
        _fields_=[('cb',ctypes.c_ulong),('PageFaultCount',ctypes.c_ulong)]+[(k,ctypes.c_size_t) for k in
            ('PeakWorkingSetSize','WorkingSetSize','QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage',
             'QuotaPeakNonPagedPoolUsage','QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage')]
    c=Counters(); c.cb=ctypes.sizeof(c)
    ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(-1),ctypes.byref(c),c.cb)
    return c.PeakWorkingSetSize


def params(mode):
    path=(ROOT/'runs/parameters-native.json' if mode=='native' else
          Path('D:/CodexRuns/bfss-gaussian-radius-momentum-20261016/parameters-center_momentum.json'))
    return json.loads(path.read_text())


def run(mode,sizes,samples):
    OUT.mkdir(parents=True,exist_ok=True)
    p=params(mode)
    (OUT/f'parameters-{mode}.json').write_text(json.dumps(p,indent=2))
    for n in sizes:
        model=GaussianBFSS(n,sparse_color_map=True)
        for sample in range(samples):
            dest=OUT/f'{mode}-N{n}-sample{sample:03d}.npz'
            if dest.exists() and dest.with_suffix('.json').exists():
                continue
            start=time.perf_counter()
            t,c,r,a,raw=model.simulate(p,20261011+n*10000+sample,stream_output=True)
            kinetic=-a['stationary_Csecond_real']-(p['k']+p['kc'])*(1-1/n**2)
            bosonic=a['boson_second_real']-a['boson_second_expected']
            np.savez_compressed(dest,time=t,C=c-a['Cprime_real']*t,
                equal_time=r-2*a['Cprime_real']*t-(kinetic+bosonic)*t*t,
                C_before_momentum_control=c,C_uncontrolled=raw,equal_time_before_controls=r)
            a['total_seconds']=time.perf_counter()-start
            a['blas_threads']=int(os.environ.get('BFSS_BLAS_THREADS','1'))
            a['peak_working_set_bytes']=peak_memory()
            a['audit_passed']=max(a[k] for k in KEYS)<=1e-7
            dest.with_suffix('.json').write_text(json.dumps(a,indent=2))
            assert a['audit_passed'],a
            progress=dict(mode=mode,N=n,sample=sample+1,samples=samples,
                seconds=a['total_seconds'],peak_GiB=a['peak_working_set_bytes']/2**30,
                audit=max(a[k] for k in KEYS))
            (OUT/f'progress-{mode}.json').write_text(json.dumps(progress,indent=2))
            print(json.dumps(progress),flush=True)
        del model
    (OUT/f'progress-{mode}.json').write_text(json.dumps(dict(status='complete',sizes=sizes,samples=samples)))


def verify():
    OUT.mkdir(parents=True,exist_ok=True)
    checks={}
    for mode in ('native','center_momentum'):
        p=params(mode)
        model=GaussianBFSS(5)
        a=model.simulate(p,20311011)
        sparse_model=GaussianBFSS(5,sparse_color_map=True)
        color_difference=(model.color_map-sparse_model.color_map).tocsr()
        color_error=float(np.max(np.abs(color_difference.data))) if color_difference.nnz else 0.
        assert color_error<1e-12
        b=sparse_model.simulate(p,20311011,stream_output=True)
        checks[mode]=dict(C=float(np.max(np.abs(a[1]-b[1]))),
            color_map_error=color_error,
            equal_time=float(np.max(np.abs(a[2]-b[2]))),
            nfev_old=a[3]['nfev'],nfev_stream=b[3]['nfev'],
            max_audit=max(b[3][k] for k in KEYS))
        assert checks[mode]['C']<1e-12 and checks[mode]['equal_time']<1e-12
        assert checks[mode]['max_audit']<1e-7
    (OUT/'streaming-verification.json').write_text(json.dumps(checks,indent=2))
    print(json.dumps(checks,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--mode',choices=('native','center_momentum'),default='native')
    parser.add_argument('--sizes',type=int,nargs='+',default=[9,11])
    parser.add_argument('--samples',type=int,default=12)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    if args.verify: verify()
    else: run(args.mode,args.sizes,args.samples)
