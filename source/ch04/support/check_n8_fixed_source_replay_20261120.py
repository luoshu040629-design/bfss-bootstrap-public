"""Compare independently recompiled coefficients to every archived kinematic row."""
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
import gzip
import json
from pathlib import Path
from functools import lru_cache
import re
from reduce_n8_fixed_rows_20261120 import KIN, SOURCE, ROOT, chunks, read, scalar, write


@lru_cache(None)
def center(label):
    if '`' in label or '.' in label or '*^' in label:
        number=re.sub(r'`{1,2}[-+]?\d*(?:\.\d*)?', '', label)
        return Decimal(number.replace('*^','E'))
    root,q=scalar(label)
    return Decimal(root).sqrt()*Decimal(int(q.numerator))/Decimal(int(q.denominator))


def main():
    archive={i:value for i,kind,value in read(SOURCE/'coefficients.json')}
    rebuilt=dict(enumerate(read(KIN/'scalar-dictionary.json'),1))
    source={i:r for i,r,_ in chunks(SOURCE,'eq-[0-9]*.json',archive)}
    groups=defaultdict(lambda:dict(rows=0,max_absolute=0,max_relative=0))
    with localcontext() as ctx:
        ctx.prec=150
        for i,row,_ in chunks(KIN,'rows-[0-9]*.json',rebuilt,True):
            a={j:center(v) for j,v in source[i].items()}
            b={j:center(v) for j,v in row.items()}
            norm=max([Decimal(1),*map(abs,a.values()),*map(abs,b.values())])
            error=max(abs(a.get(j,0)-b.get(j,0)) for j in a.keys()|b.keys())
            k=(i-1)%14619
            group='cyclicity' if k<6167 else 'hermiticity' if k<10542 else 'Gauss'
            r=groups[group];r['rows']+=1
            r['max_absolute']=max(r['max_absolute'],error)
            if error/norm>r['max_relative']:
                r.update(max_relative=error/norm,worst_original_row=i)
    report={k:{key:(str(v) if isinstance(v,Decimal) else v) for key,v in r.items()} for k,r in groups.items()}
    original=Path('D:/CodexRuns/bfss-finiteN-level8plus-upper-grid-20261107/N8')
    old_exported_row={'source':'four-term old equality export unavailable on cluster',
                      'full_chart_residual_exactly_zero':None,
                      'coefficients_checked_in_radical_basis':0}
    if original.exists():
        f=read(original/'equality-039425.json');n=39586-f['row_offset']
        terms={col-1:Fraction(val) for (r,col),val in zip(f['positions'],f['values']) if r==n}
        residual=defaultdict(Fraction);residual[1,8750]=Fraction(f['constant'][n-1])
        with gzip.open(ROOT/'with-kinematics/affine-chart.jsonl.gz','rt') as stream:
            for j,line in enumerate(stream):
                if j in terms:
                    scale,row=json.loads(line)
                    for col,a in row.items():
                        residual[scale,int(col)]+=terms[j]*Fraction(a)
        assert all(v==0 for v in residual.values())
        old_exported_row=dict(source='four-term old equality export',
                              full_chart_residual_exactly_zero=True,
                              coefficients_checked_in_radical_basis=len(residual))
    write(ROOT/'kinematic-source-comparison.json',dict(groups=report,precision_digits=150,
          old_exported_row_39586=old_exported_row,
          interpretation='Independent source-basis agreement check against archived centers, not the exact rank proof.'))
    print(report)

if __name__=='__main__':
    main()
