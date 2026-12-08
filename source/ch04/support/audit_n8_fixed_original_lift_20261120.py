"""Restore and independently replay the exact-source primal and equality dual multipliers."""
import gzip
import argparse
import json
from functools import lru_cache
from decimal import localcontext
import mpmath as mp

from build_n8_fixed_dual_lift_20261120 import exact_rows
from reduce_n8_fixed_rows_20261120 import ROOT,SOURCE,N,chunks,read,scalar,write


@lru_cache(None)
def number(label):
    r,q=scalar(label)
    return mp.sqrt(r)*mp.mpf(int(q.numerator))/int(q.denominator)


def main(snapshot=False):
    mp.mp.dps=310
    folder=ROOT/'full-fixed-source'
    lift=read(folder/'dual-lift-provenance.json')
    run=ROOT/('snapshot-solution' if snapshot else 'cluster-solution')
    moments=read(run/'moment-chart-candidate.json')
    certificate=read(run/'dual-physical-candidate.json')
    assert lift['chart_sha256']==moments['chart_sha256']==certificate['chart_sha256']
    u=list(map(mp.mpf,moments['coordinates']))
    free=read(folder/'rank-witness.json')['free_columns']
    index={j:k+1 for k,j in enumerate(free)}
    index[N]=0
    xs=[]
    scales=[]
    with gzip.open(folder/'affine-chart.jsonl.gz','rt') as f:
        for line in f:
            d,terms=json.loads(line)
            scales.append(d)
            xs.append(mp.sqrt(d)*mp.fsum(number(q)*u[index[int(k)]] for k,q in terms.items()))
    xs.append(mp.mpf(1))
    scales.append(1)
    residual=[mp.mpf(0)]*(N+1)
    source_dict={i:s for i,k,s in read(SOURCE/'coefficients.json')}
    _,obj,_=next(chunks(SOURCE,'objective-[0-9]*.json',source_dict))
    for j,q in obj.items():
        residual[j]+=number(q)
    beta=residual[N]
    primal=mp.fsum(residual[j]*xs[j] for j in range(N+1))
    dims=read(ROOT/'exact-gram/rows-ready.json')['physical_dimensions']
    dictionary=dict(enumerate(read(ROOT/'exact-gram/scalar-dictionary.json'),1))
    it=chunks(ROOT/'exact-gram','packed-[0-9]*.json',dictionary,True)
    for dim,block in zip(dims,certificate['blocks'],strict=True):
        dual={(i,j):mp.mpf(q) for i,j,q in block}
        for i in range(dim):
            for j in range(i+1):
                _,row,_=next(it)
                z=dual.get((i,j),mp.mpf(0))*(1 if i==j else 2)
                if z:
                    for k,q in row.items():
                        if k==N:
                            beta-=z*number(q)
                        else:
                            residual[k]-=z*number(q)
    assert next(it,None) is None
    residual[N]=0
    reduced=[mp.sqrt(scales[j])*q for j,q in enumerate(residual)]
    with gzip.open(folder/'dual-lift-steps.jsonl.gz','rt') as f:
        steps=[json.loads(line) for line in f]
    bypivot={s['pivot']:s for s in steps}
    alpha={}
    for pivot in lift['ordered_pivots']:
        step=bypivot[pivot]
        a=reduced[pivot]
        alpha[pivot]=a
        reduced[pivot]=0
        for k,q in step['normalized_row'].items():
            reduced[int(k)]-=a*number(q)
    multipliers={}
    for step in reversed(steps):
        p=step['pivot']
        a=alpha[p]/number(step['leading'])
        multipliers[step['source']]=a/mp.sqrt(step['source_square_class'])
        for k,q in step['dependencies']:
            alpha[k]-=a*number(q)
    raw=exact_rows()
    max_primal=mp.mpf(0)
    worst_primal=None
    dual_replay=residual[:]
    for i,row in raw.items():
        accum=[]
        y=multipliers.get(i,0)
        for k,(rad,q) in row.items():
            a=mp.sqrt(rad)*mp.mpf(int(q.numerator))/int(q.denominator)
            accum.append(a*xs[k])
            if k==N:
                beta-=y*a
            elif y:
                dual_replay[k]-=y*a
        defect=abs(mp.fsum(accum))
        if defect>max_primal:
            max_primal=defect
            worst_primal=i
    stationarity=max(map(abs,dual_replay))
    old_max=mp.mpf(0)
    old_worst=None
    from check_n8_fixed_source_replay_20261120 import center
    with localcontext() as context:
        context.prec=mp.mp.dps+15
        for i,row,_ in chunks(SOURCE,'eq-[0-9]*.json',source_dict):
            terms=[mp.mpf(str(center(q)))*xs[k] for k,q in row.items()]
            defect=abs(mp.fsum(terms))
            if defect>old_max:
                old_max=defect
                old_worst=i
    original=dict(digits=mp.mp.dps,rows=len(raw),original_variables=N,
                  K_primal=mp.nstr(primal,35),K_dual=mp.nstr(beta,35),
                  absolute_gap=mp.nstr(abs(primal-beta),25),
                  max_exact_source_primal_residual=mp.nstr(max_primal,25),worst_exact_source_primal_row=worst_primal,
                  max_original_coordinate_dual_stationarity=mp.nstr(stationarity,25),
                  max_archive_center_primal_residual=mp.nstr(old_max,25),worst_archive_center_row=old_worst,
                  original_equality_multipliers_reconstructed=True,strict_interval_certificate=False,
                  pass_exact_source_equality_and_gap_1e7=all(v<=mp.mpf('1e-7') for v in (max_primal,stationarity,abs(primal-beta))))
    write(ROOT/('snapshot-original-coordinate-primal-dual-audit.json' if snapshot else 'original-coordinate-primal-dual-audit.json'),original)
    with gzip.open(run/'equality-dual-multipliers.json.gz','wt') as f:
        json.dump({i:mp.nstr(v,290) for i,v in multipliers.items()},f)
    print(json.dumps(original),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--snapshot',action='store_true')
    main(parser.parse_args().snapshot)
