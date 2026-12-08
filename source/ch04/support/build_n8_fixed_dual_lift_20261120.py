"""Preserve the sparse exact row operations needed to restore equality multipliers."""
from collections import Counter
import gzip
import hashlib
import json
import math
from reduce_n8_fixed_rows_20261120 import ROOT,SOURCE,KIN,N,chunks,fmpq,product_class,read,scalar,write


def exact_rows():
    dictionary={i:(kind,s) for i,kind,s in read(SOURCE/'coefficients-after-eq.json')}
    rows={}
    for i,row,ex in chunks(SOURCE,'eq-[0-9]*.json',dictionary):
        if ex and all(k!='approximate' for k,s in row.values()):
            rows[i]={j:scalar(s) for j,(k,s) in row.items() if s!='0'}
    for folder,pattern in [(KIN,'rows-[0-9]*.json'),(ROOT/'exact-ward','rows-[0-9]*.json'),
                           (ROOT/'exact-gram','symrows-[0-9]*.json')]:
        d=dict(enumerate(read(folder/'scalar-dictionary.json'),1))
        for i,row,_ in chunks(folder,pattern,d,True):
            rows[i]={j:scalar(s) for j,s in row.items() if s!='0'}
    return rows


def main():
    folder=ROOT/'full-fixed-source'
    proof=read(folder/'rank-audit.json')
    witness=read(folder/'rank-witness.json')
    with gzip.open(folder/'affine-chart.jsonl.gz','rt') as f:
        scales=[json.loads(line)[0] for line in f]
    scales.append(1)
    raw=exact_rows()
    assert len(raw)==proof['exact_rows_processed']
    rational=[]
    for i,row in raw.items():
        dr=product_class(next(iter(row.values()))[0],scales[next(iter(row))]) if row else 1
        vec={}
        for j,(rad,q) in row.items():
            t=rad*scales[j]*dr
            k=math.isqrt(t)
            assert k*k==t
            vec[j]=q*k/dr
        rational.append((i,vec,dr))
    rational.sort(key=lambda p:(p[0]!=44647,len(p[1]),p[0]))
    freq=Counter(j for _,row,_ in rational for j in row)
    order={j:k for k,j in enumerate(sorted(range(N),key=lambda j:(freq[j],j)))}
    order[N]=N
    selected={i for i,j in witness['pivot_rows_and_columns']}
    basis={}
    steps=[]
    with gzip.open(folder/'dual-lift-steps.jsonl.gz','wt') as stream:
        for i,source,dr in rational:
            if i not in selected:
                continue
            row=source.copy()
            deps=[]
            while row:
                j=min(row,key=order.__getitem__)
                a=row.pop(j)
                if j not in basis:
                    assert j!=N
                    basis[j]={k:v/a for k,v in row.items()}
                    item=dict(source=i,pivot=j,source_square_class=dr,leading=str(a),
                              dependencies=[[col,str(q)] for col,q in deps],
                              normalized_row={k:str(v) for k,v in basis[j].items()})
                    stream.write(json.dumps(item,separators=(',',':'))+'\n')
                    steps.append((i,j))
                    break
                deps.append((j,a))
                for k,v in basis[j].items():
                    new=row.get(k,0)-a*v
                    if new:row[k]=new
                    else:row.pop(k,None)
            else:
                raise ArithmeticError('A selected independent source row reduced to zero')
    assert [list(x) for x in steps]==witness['pivot_rows_and_columns']
    dest=folder/'dual-lift-steps.jsonl.gz'
    write(folder/'dual-lift-provenance.json',dict(rows=len(steps),chart_sha256=proof['exact_chart_sha256'],ordered_pivots=sorted(basis,key=order.__getitem__),
          row_operation_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),
          convention='A_i(x)/sqrt(source_square_class) after x_j=sqrt(scale_j)*u_j. B_p=(A_i-sum(a_pq B_q))/leading.',
          exactly_reproduced_rank_witness=True))
    print('Exact dual lift operations reproduced',len(steps),'pivots',flush=True)


if __name__=='__main__':
    main()
