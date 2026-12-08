"""Independent one-sided certificate audit, including exact rational PSD checks.

No primal candidate, solver status, or optimality gap is needed. An exact
claim applies to the exported finite SDP. Numerical tolerance alone is never
promoted to an exact bound on an unbounded moment space.
"""
from pathlib import Path
import argparse,json,time
from fractions import Fraction as Q
from dual_source import ROOT,chunk,rational

def rational_psd(M):
    M=[row.copy() for row in M];n=len(M);positive=0;zeros=0
    for k in range(n):
        pivot=M[k][k]
        if pivot<0:return dict(passed=False,negative_ldl_pivot=str(pivot),pivot_index=k)
        if not pivot:
            if any(M[j][k] for j in range(k+1,n)):
                return dict(passed=False,zero_pivot_nonzero_cross=True,pivot_index=k)
            zeros+=1;continue
        positive+=1
        for i in range(k+1,n):
            if not M[i][k]:continue
            for j in range(i,n):
                M[j][i]-=M[j][k]*M[i][k]/pivot;M[i][j]=M[j][i]
    return dict(passed=True,positive_pivots=positive,zero_pivots=zeros)

def audit(certificate,data=None,output=None):
    certificate=Path(certificate);data=Path(data or ROOT/'data');cert=json.loads(certificate.read_text())
    meta=json.loads((data/'manifest.json').read_text());direction=cert['direction'];sign=1 if direction=='lower' else -1
    n=meta['Variables'];lam={int(k):rational(v) for k,v in cert['lambda_sparse'].items()};w={int(k):rational(v) for k,v in cert['w_sparse'].items()}
    dims=meta['Dimensions']+[1];length=sum(v*(v+1)//2 for v in dims)
    if any(j<0 or j>=meta['EqualityRows'] for j in lam) or any(j<0 or j>=length for j in w):raise ValueError('Invalid certificate index')
    args=(cert['temperature'],cert['radius']);obj=chunk(data,'observables.json',*args)[0]
    residual=[Q(0)]*n
    for j,v in obj.items():
        if j>=0:residual[j]=sign*v
    dual=sign*obj.get(-1,Q(0));roundstat=[Q(0)]*n;roundobjective=Q(0);quantization=Q(1,10**(meta['ExportDigits']-2))
    at=0
    for name in meta['EqualityFiles']:
        raw=json.loads((data/name).read_text());count=raw['rows'];active={j for j in lam if at<=j<at+count}
        if active:
            rows=chunk(data,name,*args)
            for j in active:
                mult=lam[j]
                for k,v in rows[j-at].items():
                    if k==-1:dual-=v*mult;roundobjective+=abs(v*mult)*quantization
                    else:residual[k]-=v*mult;roundstat[k]+=abs(v*mult)*quantization
        at+=count
    if at!=meta['EqualityRows']:raise ValueError('Equality count mismatch')
    offset=0;reports=[]
    for b,dim in enumerate(dims):
        size=dim*(dim+1)//2;active=[j for j in w if offset<=j<offset+size]
        if not active:
            reports.append(dict(block=b+1,dimension=dim,zero_matrix=True,passed=True));offset+=size;continue
        rows=chunk(data,meta['PSDFiles'][b],*args) if b<len(meta['Dimensions']) else [obj]
        M=[[Q(0) for _ in range(dim)] for _ in range(dim)];k=0
        for i in range(dim):
            for j in range(i+1):
                mult=w.get(offset+k,Q(0));M[i][j]=M[j][i]=mult/(1 if i==j else 2)
                if mult:
                    for q,v in rows[k].items():
                        if q==-1:dual-=v*mult;roundobjective+=abs(v*mult)*quantization
                        else:residual[q]-=v*mult;roundstat[q]+=abs(v*mult)*quantization
                k+=1
        check=rational_psd(M);reports.append(dict(block=b+1,dimension=dim,**check));offset+=size
    exact=all(v==0 for v in residual);psd=all(r['passed'] for r in reports);bound=dual/sign
    report=dict(direction=direction,threshold='1e-7',solver_status_required=False,primal_feasibility_required=False,
        optimality_gap_required=False,stationarity_exact=exact,stationarity_max=str(max(map(abs,residual))),
        all_original_dual_psd_exact=psd,original_variables_replayed=n,original_equalities_replayed=at,
        original_cones_replayed=len(reports),active_equality_multipliers=len(lam),active_psd_entries=len(w),
        certified_exported_model=exact and psd,bound_decimal=float(bound),bound_rational=str(bound),
        accepted_bound=float(bound) if exact and psd else None,
        export_uncertainty_stationarity_estimate=float(max(roundstat)),
        export_uncertainty_objective_estimate=float(roundobjective),
        exact_claim_scope='exported finite SDP, decimal source interpreted as rational',
        rigorous_unrounded_source_bound=False,source_uncertainty_requires_global_moment_control=True,
        psd=reports,updated=time.strftime('%Y-%m-%d %H:%M:%S'))
    output=Path(output or certificate.with_name(certificate.name.replace('-certificate.json','-audit.json')))
    output.write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k not in ('psd','bound_rational')}),flush=True)
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--certificate',required=True);p.add_argument('--data');p.add_argument('--output')
    a=p.parse_args();audit(a.certificate,a.data,a.output)
