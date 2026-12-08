"""Re-evaluate source coefficients and retained elimination at a new T and radius."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import argparse,json,sys,time
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;WORK=ROOT/'recheck-workpoint-20261024';HPC=ROOT/'gmp-full-20261020/multicore/hpc'
sys.path[:0]=[str(ROOT),'D:/CodexRuns/bfss-level8-static/numeric-audit-deps']
import numpy as np
from scipy import sparse,linalg
from thermal_model import assemble,unpack
from identity_eeb_face import build
from precise_affine_reuse import run


def main():
    p=argparse.ArgumentParser();p.add_argument('--channels',type=int,choices=[51,139],required=True)
    p.add_argument('--temperature',required=True);p.add_argument('--radius',required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--fast-only',action='store_true',help='Validate map reuse without falling back to full elimination')
    a=p.parse_args();base=a.output.resolve();base.mkdir(parents=True,exist_ok=True)
    from workspace_lock import acquire
    acquire(base,'prepare')
    old=WORK/'fermion-within8-20261025' if a.channels==51 else WORK
    data=old/'data' if a.channels==51 else HPC/'data'
    prior=old/'prepared' if a.channels==51 else HPC/'reuse-full-20261019'
    cache=base/'original-cache';face=base/'identity-face';prepared=base/'prepared';cache.mkdir(exist_ok=True)
    config=dict(channels=a.channels,temperature=a.temperature,radius=a.radius,data=str(data),cache=str(cache),
                face=str(face),prepared=str(prepared),base=str(base),threshold='1e-7',energy_positive=True)
    if (base/'point.json').exists() and json.loads((base/'point.json').read_text())!=config:raise ValueError('Different point already exists')
    if (base/'status.json').exists() and json.loads((base/'status.json').read_text()).get('stage')=='prepared':
        print(json.dumps(dict(stage='reused-completed-preparation',point=str(base))),flush=True);return
    (base/'point.json').write_text(json.dumps(config,indent=2))
    def status(stage,**kw):
        r=dict(stage=stage,updated=time.strftime('%Y-%m-%d %H:%M:%S'),channels=a.channels,temperature=a.temperature,**kw)
        (base/'status.json').write_text(json.dumps(r,indent=2));print(json.dumps(r),flush=True)
    status('assembling-original-source')
    E,h,G,f,O,o,info=assemble(data,a.temperature,a.radius,energy_positive=True)
    for name,matrix in [('E',E),('G',G),('O',O)]:sparse.save_npz(cache/(name+'.npz'),matrix)
    np.savez(cache/'arrays.npz',h=h,f=f,o=o);(cache/'info.json').write_text(json.dumps(info,indent=2))
    del E,h,G,f,O,o
    status('verifying-identity-face');build(data,face,a.temperature,a.radius)
    # The legacy 51-channel file stores a square pivot set, not triangular pairs.
    split=0 if a.channels==51 else 18461
    status('high-precision-parameterization')
    anchor=HERE/'T0p60/channels139'
    fast=False
    if a.channels==139 and base!=anchor.resolve() and (anchor/'status.json').exists() and json.loads((anchor/'status.json').read_text()).get('stage')=='prepared':
        from interpolate_map import propose
        anchor_config=json.loads((anchor/'point.json').read_text());newprior=anchor/'prepared'
        proposal=base/'radius-map-proposal.jsonl.gz'
        status('proposing-parameter-map')
        try:
            propose(prior,newprior,'3707/9000',anchor_config['radius'],a.radius,a.temperature,data,cache,face,proposal)
            prior=newprior
            run(prepared,448,data=data,prior=prior,face=face,split=split,temperature=a.temperature,
                radius_value=a.radius,sparse_only=True,supplied_affine=proposal)
            fast=True
        except ArithmeticError as exc:
            status('parameter-map-rejected-rebuilding',reason=str(exc))
            if a.fast_only:raise
    if not fast:
        if a.fast_only:raise ArithmeticError('No validated reusable map')
        run(prepared,448,data=data,prior=prior,face=face,split=split,temperature=a.temperature,
            radius_value=a.radius,center_from=prior,sparse_only=True)
    status('physical-image-decomposition')
    G=sparse.load_npz(base/'G.npz');f=np.load(base/'arrays.npz')['f']
    dims=[r['dimension'] for r in json.loads((base/'inspection.json').read_text())['blocks']]
    cols=np.load(old/'physical-image.npz')['columns'];sc=[];weights=[];at=0
    mag=np.maximum(abs(f),np.asarray(abs(G).max(axis=1).toarray()).ravel())
    for n in dims:
        k=n*(n+1)//2;M=unpack(mag[at:at+k],n);d=1/np.sqrt(np.maximum(abs(np.diag(M)),max(np.max(abs(M))*1e-12,1e-12)))
        ii,jj=np.tril_indices(n);sc.extend(d[ii]*d[jj]);weights.extend(np.where(ii==jj,1.,2.));at+=k
    M=sparse.diags(np.array(sc)*np.sqrt(weights))@G[:,cols]
    norm=np.sqrt(np.asarray(M.power(2).sum(axis=0)).ravel());active=norm>1e-40
    M=M[:,active]@sparse.diags(1/norm[active]);cols=cols[active]
    ev,U=linalg.eigh((M.T@M).toarray());np.savez_compressed(base/'physical-image.npz',columns=cols,scale=1/norm[active],eigenvalues=ev,eigenvectors=U)
    status('prepared',original_equalities=info['equalities'],original_cones=len(info['dimensions']),
           reduced_coordinates=G.shape[1],physical_image_rank=int(np.sum(ev>ev[-1]*1e-12)))


if __name__=='__main__':main()
