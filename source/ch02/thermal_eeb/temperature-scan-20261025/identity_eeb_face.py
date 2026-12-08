"""Verify positive identity exposing functionals using all source digits.

Adapted from the previously audited finite-N / EEB identity construction.
Produces implied equations and exposers; does not project or delete PSD blocks.
"""
from pathlib import Path
from fractions import Fraction
import json
import numpy as np
import mpmath as mp
from scipy import sparse


def build(data,out,temperature='1/2',radius='3707/9000'):
    data=Path(data);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    mp.mp.dps=100
    meta=json.loads((data/'manifest.json').read_text())
    inventory=json.loads((data.parent/'template-inspection.json').read_text())['Inventory']
    def rational(s):
        q=Fraction(s);return mp.mpf(q.numerator)/q.denominator
    beta=1/rational(temperature);r=rational(radius)
    nvar=meta['Variables'];dims=meta['Dimensions']
    offsets=np.r_[0,np.cumsum([n*(n+1)//2 for n in dims])]
    def source(b):
        obj=json.loads((data/meta['PSDFiles'][b]).read_text());rows=[{} for _ in range(obj['rows'])]
        for kind in ('matrix','constant'):
            for term in obj[kind]:
                fac=r**term['radius_power']*beta**term['beta_power']
                for pos,value in zip(term['positions'],term['values']):
                    i=pos[0]-1;j=pos[1]-1 if kind=='matrix' else -1
                    rows[i][j]=rows[i].get(j,mp.mpf(0))+mp.mpf(str(value).replace('D','e'))*fac
        return rows
    def exact_source(b):
        obj=json.loads((data/meta['PSDFiles'][b]).read_text());rows=[{} for _ in range(obj['rows'])]
        for kind in ('matrix','constant'):
            for term in obj[kind]:
                fac=Fraction(radius)**term['radius_power']/Fraction(temperature)**term['beta_power']
                for pos,value in zip(term['positions'],term['values']):
                    i=pos[0]-1;j=pos[1]-1 if kind=='matrix' else -1
                    rows[i][j]=rows[i].get(j,Fraction(0))+Fraction(str(value).replace('D','e'))*fac
        return rows
    def at(rows,i,j):
        i,j=max(i,j),min(i,j);return rows[i*(i+1)//2+j]
    def add(dest,row,factor):
        for j,v in row.items():dest[j]=dest.get(j,mp.mpf(0))+factor*v
    eq=[];eqmap=[];kernels=[];proofs=[];exposer_rows={}
    groups=[v for v in inventory if v['Irrep']==[0,0,0,0]]
    for group in groups:
        indices=[b-1 for b in group['PSDIndices']];n=dims[indices[0]]
        rows=[source(b) for b in indices];exact=[exact_source(b) for b in indices];identities=[]
        for i in range(n):
            a=at(rows[0],i,i);b=at(rows[1],i,i)
            if a.get(-1)==1 and b.get(-1)==1 and all(v==0 for j,v in a.items() if j!=-1) and all(v==0 for j,v in b.items() if j!=-1):
                identities.append(i)
        if len(identities)!=2:raise ValueError('Expected the real and imaginary identity columns: '+str(identities))
        top=list(range(n//2))+list(range(n,3*n//2));bottom=list(range(n//2,n))+list(range(3*n//2,2*n))
        for identity in identities:
            t=top[identity];bot=bottom[identity]
            l4=at(rows[5],t,t);l5=at(rows[6],t,t);l6=at(rows[7],t,t)
            c1=min((j for j in l4 if j>=0),key=lambda j:l4[j])
            c2=min((j for j in l5 if j>=0),key=lambda j:l5[j])
            gamma1=l6.get(c1,0)/(-l4[c1]);gamma2=l6.get(c2,0)/(-l5[c2])
            total=1+gamma1+gamma2
            weights=[total/8,total/4,total/2,gamma1,gamma2,mp.mpf(1)]
            assert min(weights)>0
            eg1=at(exact[7],t,t)[c1]/(-at(exact[5],t,t)[c1])
            eg2=at(exact[7],t,t)[c2]/(-at(exact[6],t,t)[c2]);etotal=1+eg1+eg2
            ew=[etotal/8,etotal/4,etotal/2,eg1,eg2,Fraction(1)];ep={}
            for j in range(6):
                coeff={t:1,bot:-1} if j<3 else {t:1}
                for u,cu in coeff.items():
                    for v,cv in coeff.items():
                        for col,val in at(exact[j+2],u,v).items():
                            ep[col]=ep.get(col,Fraction(0))+ew[j]*cu*cv*val
            if any(ep.values()):raise ArithmeticError('Exact decimal-rational exposure identity failed')
            proof={};kernel_spec=[]
            for j in range(6):
                bidx=indices[j+2];coeff={t:mp.mpf(1),bot:mp.mpf(-1)} if j<3 else {t:mp.mpf(1)}
                weight=weights[j]
                for u,cu in coeff.items():
                    for v,cv in coeff.items():
                        add(proof,at(rows[j+2],u,v),weight*cu*cv)
                for u in range(2*n):
                    line={};packed={}
                    for v,cv in coeff.items():
                        add(line,at(rows[j+2],u,v),cv)
                        pidx=int(offsets[bidx]+max(u,v)*(max(u,v)+1)//2+min(u,v))
                        packed[pidx]=packed.get(pidx,mp.mpf(0))+cv
                    eq.append(line);eqmap.append(packed)
                kernels.append(dict(block=bidx,entries={str(q):str(v) for q,v in coeff.items()},weight=mp.nstr(weight,90)))
                for u,cu in coeff.items():
                    for v,cv in coeff.items():
                        pidx=int(offsets[bidx]+max(u,v)*(max(u,v)+1)//2+min(u,v))
                        exposer_rows[pidx]=exposer_rows.get(pidx,mp.mpf(0))+weight*cu*cv
            err=max(map(abs,proof.values()),default=mp.mpf(0))
            proofs.append(dict(psd_indices=group['PSDIndices'],identity_column=identity,
                               exact_decimal_rational_identity=True,
                               functional_max_residual=mp.nstr(err,50),minimum_positive_weight=str(min(weights))))
            if err>mp.mpf('1e-60'):
                raise ArithmeticError('Identity exposing functional failed: '+str(proofs[-1]))
    ii=[];jj=[];vv=[];h=[];li=[];lj=[];lv=[]
    raw=[]
    for i,(row,mapping) in enumerate(zip(eq,eqmap)):
        h.append(float(row.get(-1,0)))
        raw.append({str(j):mp.nstr(v,90) for j,v in row.items() if v})
        for j,v in row.items():
            if j>=0 and v:ii.append(i);jj.append(j);vv.append(float(v))
        for j,v in mapping.items():
            if v:li.append(i);lj.append(j);lv.append(float(v))
    F=sparse.coo_matrix((vv,(ii,jj)),shape=(len(eq),nvar)).tocsr()
    L=sparse.coo_matrix((lv,(li,lj)),shape=(len(eq),int(offsets[-1])+1)).tocsr()
    sparse.save_npz(out/'implied-equalities.npz',F);sparse.save_npz(out/'face-row-map.npz',L)
    np.save(out/'implied-constants.npy',np.asarray(h))
    (out/'implied-source-rows.json').write_text(json.dumps(raw))
    report=dict(passed=True,source_digits=meta['ExportDigits'],working_digits=100,
        temperature=temperature,radius=radius,implied_rows=len(eq),kernels=kernels,proofs=proofs,
        all_original_psd_blocks_retained=True,psd_projection=False,
        interpretation='numerically verified positive exposure; final original-coordinate certificate still required')
    (out/'identity-exposure-proof.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(dict(passed=True,implied_rows=len(eq),groups=len(groups),proofs=proofs)),flush=True)
    return F,np.asarray(h),L,report

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--data',default=str(Path(__file__).parent/'data'))
    p.add_argument('--output',required=True);a=p.parse_args();build(a.data,a.output)
