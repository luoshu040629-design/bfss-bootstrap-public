"""Run a modest finite-N ensemble, preserving other workspace calculations."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
os.environ['OMP_NUM_THREADS']='2'
import json
import time
import numpy as np
from gaussian_bfss import GaussianBFSS,thermal_parameters,ROOT,X2

out=ROOT/'runs';out.mkdir(exist_ok=True)
start=time.perf_counter()
for N in (3,5,7):
    model=GaussianBFSS(N)
    for mode in ('native','matched'):
        params=thermal_parameters(None if mode=='native' else X2)
        (out/f'parameters-{mode}.json').write_text(json.dumps(params,indent=2),encoding='utf-8')
        for sample in range(12):
            tag=f'{mode}-N{N}-sample{sample:03d}'
            path=out/(tag+'.npz')
            if path.exists():
                old=np.load(path)
                valid='C_uncontrolled' in old and len(old['time'])==41
                old.close()
                if valid:continue
            seed=20261011+N*10000+sample
            ts,c,e,audit,raw=model.simulate(params,seed)
            np.savez_compressed(path,time=ts,C=c,C_uncontrolled=raw,equal_time=e)
            (out/(tag+'.json')).write_text(json.dumps(audit,indent=2),encoding='utf-8')
            progress=dict(N=N,mode=mode,sample=sample+1,samples_per_size=12,
                          elapsed=time.perf_counter()-start,seconds=audit['seconds'])
            (ROOT/'progress.json').write_text(json.dumps(progress,indent=2),encoding='utf-8')
            print(json.dumps(progress),flush=True)
    del model
(ROOT/'progress.json').write_text(json.dumps(dict(status='complete',elapsed=time.perf_counter()-start)),encoding='utf-8')
