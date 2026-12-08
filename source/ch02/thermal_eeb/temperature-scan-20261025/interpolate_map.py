"""Propose a radius-dependent affine map; full coefficient replay must validate it.

This interpolation is an algebraic acceleration, not a physical interpolation:
no resulting SDP is used unless every original equation's affine coefficients
are checked at the new radius. The constant offset is independently refined.
"""
from pathlib import Path
import gzip,json
import gmpy2 as g
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


def propose(old,new,radius_old,radius_new,radius,temperature,data,cache,face,out):
    old,new,data,cache,face,out=map(Path,(old,new,data,cache,face,out));g.get_context().precision=448
    zero=g.mpfr(0);r=g.mpfr(g.mpq(radius));beta=1/g.mpfr(g.mpq(temperature))
    theta=(r-g.mpfr(g.mpq(radius_old)))/(g.mpfr(g.mpq(radius_new))-g.mpfr(g.mpq(radius_old)))
    meta=json.loads((data/'manifest.json').read_text());coords=json.loads((new/'coordinate-map.json').read_text())
    P=[];d=[]
    with gzip.open(old/'centered-affine-map.jsonl.gz','rt') as a,gzip.open(new/'centered-affine-map.jsonl.gz','rt') as b:
        for x,y in zip(a,b):
            ca,aa=json.loads(x);cb,bb=json.loads(y);aa={int(j):g.mpfr(v) for j,v in aa};bb={int(j):g.mpfr(v) for j,v in bb}
            row={j:aa.get(j,zero)+theta*(bb.get(j,zero)-aa.get(j,zero)) for j in aa.keys()|bb.keys()}
            P.append({j:v for j,v in row.items() if v});d.append(g.mpfr(ca)+theta*(g.mpfr(cb)-g.mpfr(ca)))
    eq=[];h=[]
    for name in meta['EqualityFiles']:
        raw=json.loads((data/name).read_text());rows=[{} for _ in range(raw['rows'])];const=[zero]*len(rows)
        for kind in ['matrix','constant']:
            for term in raw[kind]:
                factor=r**term['radius_power']*beta**term['beta_power']
                for pos,v in zip(term['positions'],term['values']):
                    i=pos[0]-1;v=g.mpfr(str(v).replace('D','e'))*factor
                    if kind=='constant':const[i]+=v
                    else:j=pos[1]-1;rows[i][j]=rows[i].get(j,zero)+v
        eq.extend(rows);h.extend(const)
    for row in json.loads((face/'implied-source-rows.json').read_text()):
        eq.append({int(j):g.mpfr(v) for j,v in row.items() if int(j)>=0});h.append(g.mpfr(row.get('-1','0')))
    pr=np.asarray(coords['pivot_rows']);pc=np.asarray(coords['pivot_columns'])
    E=sparse.vstack([sparse.load_npz(cache/'E.npz'),sparse.load_npz(face/'implied-equalities.npz')],format='csr')
    A=E[pr][:,pc];rs=1/np.maximum(1.,np.asarray(abs(A).max(axis=1).toarray()).ravel());A=sparse.diags(rs)@A
    cs=1/np.maximum(1e-30,np.asarray(abs(A).max(axis=0).toarray()).ravel());lu=splu((A@sparse.diags(cs)).tocsc())
    history=[]
    for _ in range(10):
        residual=[-h[i]-sum((v*d[j] for j,v in eq[i].items()),zero) for i in pr];error=max(map(abs,residual));history.append(str(error))
        if error<g.mpfr('1e-65'):break
        correction=cs*lu.solve(rs*np.array([float(v) for v in residual]))
        for j,v in zip(pc,correction):d[j]+=g.mpfr(format(float(v),'.17g'))
    if error>=g.mpfr('1e-55'):raise ArithmeticError('Affine offset refinement failed')
    out.parent.mkdir(exist_ok=True,parents=True)
    with gzip.open(out,'wt',encoding='utf-8',compresslevel=3) as stream:
        for c,row in zip(d,P):stream.write(json.dumps([format(c,'.105g'),[[j,format(v,'.105g')] for j,v in row.items()]],separators=(',',':'))+'\n')
    out.with_suffix('.json').write_text(json.dumps(dict(radius=radius,theta=str(theta),offset_refinement=history,
        all_row_coefficient_verification_still_required=True),indent=2))
