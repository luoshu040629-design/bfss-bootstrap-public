"""Certify additional three-moment duals where exact contact refinement is delicate."""
from pathlib import Path
import json,types
import combined as co
R=Path(__import__('os').environ.get('BFSS_RESULTS_ROOT',str(Path(__file__).resolve().parents[3]/'results')))/'ch05/joint'
source=Path(__file__).resolve().parents[1]/'three_moment/explore.py'
sample=types.ModuleType('sample_three');sample.__file__=str(source)
exec(compile(source.read_text().split('\nresults=[]')[0],str(source),'exec'),sample.__dict__)
rows=json.loads((R/'all-stage-curves.json').read_text());certificates=[]
for row in rows:
    flags=[k for k in row if k.startswith('three_') and k.endswith('_analytic_fallback')]
    for key in flags:
        _,comp,side,*rest=key.split('_');p=1 if comp=='P' else 2
        q=sample.solve(float(row['sigma']),p,side)
        a,b,c=[co.M(str(q[k])) for k in ['a','b','c']]
        if a<0 and a>co.M('-1e-12'):a=co.M(0)
        if c<0 and c>co.M('-1e-12'):c=co.M(0)
        bound,cert=co.old.verified_dual(a,b,c,p,1 if side=='upper' else -1,co.M(row['sigma']))
        row[f'three_{comp}_{side}']=co.v.decimal_out(bound,up=side=='upper')
        row.pop(key);row[f'three_{comp}_{side}_continuous_dual_refined']=True
        certificates.append({'sigma':row['sigma'],'component':comp,'side':side,'bound':row[f'three_{comp}_{side}'],'Certificate':cert})
        print('Certified supplementary stage-II curve',row['sigma'],comp,side,flush=True)
(R/'all-stage-curves.json').write_text(json.dumps(rows,indent=2))
(R/'stage-II-supplementary-certificates.json').write_text(json.dumps(certificates,indent=2))
