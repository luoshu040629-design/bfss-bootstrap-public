"""Lift an incumbent of the high-precision parameterization to original rows."""
from pathlib import Path
import argparse,json,gzip,shutil
import gmpy2 as g
import numpy as np
from certificate_precision import bits_for_texts, format_mpfr
ROOT=Path(__file__).parent

def run(prepared,source,out,direction,cache=None,face=None):
    prepared,source,out=map(Path,(prepared,source,out));out.mkdir(parents=True,exist_ok=True)
    texts=(source/f'{direction}-x.txt').read_text().split()
    bits=bits_for_texts(texts);g.get_context().precision=bits
    mapping=json.loads((prepared/'coordinate-map.json').read_text())
    z=[g.mpfr(v) for v in texts]
    if len(z)!=mapping['reduced_variables']:raise ValueError('coordinate count')
    x=[]
    with gzip.open(prepared/'centered-affine-map.jsonl.gz','rt',encoding='utf-8') as stream:
        for line in stream:
            c,terms=json.loads(line);v=g.mpfr(c)
            for j,a in terms:v+=g.mpfr(a)*z[j]
            x.append(v)
    (out/f'{direction}-preliminary-x.txt').write_text('\n'.join(format_mpfr(v,bits) for v in x)+'\n')
    cache=Path(cache) if cache else ROOT/'finiteN-method-20261019/rank-refinement/original-cache'
    face=Path(face) if face else ROOT/'finiteN-method-20261019/identity-face'
    info=json.loads((cache/'info.json').read_text())
    info['numerical_configuration']=dict(precision_bits=bits,all_retained_source_coefficients=True,
        original_psd_blocks=len(info['dimensions']),tensors_recomputed=False,high_precision_affine_map=True,
        full_original_audit_required=True,source_candidate=str(source))
    (out/'model-summary.json').write_text(json.dumps(info,indent=2))
    result=json.loads((source/f'{direction}-solver.json').read_text());result['accepted']=False
    result['original_source_audit_required']=True;result['reduced_diagnostics_only']=True
    (out/f'{direction}-solver.json').write_text(json.dumps(result,indent=2))
    neq=info['equalities']+len(json.loads((face/'implied-source-rows.json').read_text()))
    w=np.loadtxt(source/f'{direction}-w.txt')
    shutil.copy2(source/f'{direction}-w.txt',out/f'{direction}-unfolded-w.txt')
    np.savez_compressed(out/f'{direction}-before-face-lift.npz',x=np.array([float(v) for v in x]),
        lambda_extended=np.zeros(neq),w_unfolded=w)
    pr=np.array(mapping['pivot_rows'],dtype=int);pc=np.array(mapping['pivot_columns'],dtype=int)
    np.savez_compressed(out/'affine-coordinates.npz',pivot_rows=pr,pivot_columns=pc,
        remaining_rows=np.setdiff1d(np.arange(neq),pr),free_columns=np.array(mapping['free_columns']))
    (out/f'{direction}-lift.json').write_text(json.dumps(dict(original_variables=len(x),original_equalities=info['equalities'],
        full_original_psd_blocks=len(info['dimensions']),reduced_variables=len(z),max_coordinate=str(max(map(abs,x))),
        source_audit_pending=True),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--prepared',required=True);p.add_argument('--source',required=True)
    p.add_argument('--output',required=True);p.add_argument('--direction',choices=['lower','upper'],required=True)
    p.add_argument('--cache');p.add_argument('--face')
    a=p.parse_args();run(a.prepared,a.source,a.output,a.direction,a.cache,a.face)
