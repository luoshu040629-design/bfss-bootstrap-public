"""Warm start from the mean of the two audited .356 endpoints."""
import hashlib,json,time
from decimal import Decimal as D,getcontext
from functools import lru_cache
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent;MODEL=ROOT/'model';REF=ROOT.parent/'largeN-native9-x0p356-20261126-v1';getcontext().prec=800;mp.mp.dps=800
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
@lru_cache(maxsize=131072)
def coeff(a):return sum(D(n)/D(q)*radical(d) for d,n,q in a)
@lru_cache(maxsize=4096)
def radical(d):return D(d).sqrt()
def main():
    began=time.time();seal=read(MODEL/'result.json');assert seal['Passed'];coords=read(MODEL/'coordinates.json');out=MODEL/'initial';assert not out.exists();out.mkdir();native={};proof=[]
    for side in ['lower','upper']:
        base=REF/'reduction/native9-control/trials/extrapolated-dual'/side;accepted=read(base/'validated-result.json');assert accepted['Passed'];doc=read(base/'original-coordinate-values.json');assert doc['AllOriginalCoordinatesReconstructed']
        for j,v in zip(doc['Indices'],doc['Values']):native[j]=native.get(j,D(0))+D(v)/2
        proof.append(dict(Direction=side,ValidatedSHA256=sha(base/'validated-result.json'),PrimalSHA256=sha(base/'original-coordinate-values.json')))
    compact={j:native[original] for original,j in coords['OriginalToCompact']};compact[0]=D(1);x=D(89)/250;compact[coords['X']]=x;compact[coords['Square']]=x*x
    for original,j in coords['Products']:compact[j]=x*native[original]
    if 'ExtraSquareCoordinate' in coords:
        kval=sum((coeff(tuple(tuple(t) for t in terms))*compact[j] for j,terms in coords['Objectives']['K']),D(0));compact[coords['ExtraSquareCoordinate']]=kval*kval
    free=coords['OriginalFreeCoordinateIndices'];y={j:compact[j] for j in free};y[0]=D(1);q=D(2)**seal['ObjectiveScaleExactPowerTwo'];mu=q*D('1e-3')/sum(seal['PSDDimensions']);ridge=D('1e-4');solver=0
    (out/'x.txt').write_text(str(len(free))+' 1\n'+'\n'.join(str(y[j]) for j in free)+'\n')
    for block in seal['Blocks']:
        n=block['Dimension']
        if not n:continue
        assert sha(block['Path'])==block['SHA256'];a=[[D(0) for j in range(n)] for i in range(n)]
        with Path(block['Path']).open() as f:
            next(f)
            for l in f:
                d=json.loads(l);i,j=d['I']-1,d['J']-1;v=sum((coeff(tuple(tuple(t) for t in terms))*y[k] for k,terms in d['Terms']),D(0));a[i][j]=a[j][i]=v
        for i in range(n):a[i][i]+=ridge
        matrix=mp.matrix([[mp.mpf(str(v)) for v in row] for row in a]);mp.cholesky(matrix);dual=mp.mpf(str(mu))*(matrix**-1);dual=(dual+dual.T)/2;mp.cholesky(dual)
        for label,values in [('X',[str(v) for row in a for v in row]),('Y',[mp.nstr(dual[i,j],780) for i in range(n) for j in range(n)])]:(out/(label+'_matrix_'+str(solver)+'.txt')).write_text(str(n)+' '+str(n)+'\n'+'\n'.join(values)+'\n')
        solver+=1;(MODEL/'seed-progress.json').write_text(json.dumps(dict(Blocks=solver,Total=len(seal['PSDDimensions']),Seconds=time.time()-began)))
    result=dict(Passed=True,ModelSealSHA256=sha(MODEL/'result.json'),SourceX2='0.356',Source='average of independently audited lower and upper native9 primal endpoints',SourceProofs=proof,PositivePrimalAndDualStartsCheckedAt800Digits=True,PrimalDiagonalRidge=str(ridge),PhysicalInitialTotalComplementarity='1e-3',PrimalAndDualFeasibilityNotAssumed=True,Files={p.name:sha(p) for p in out.iterdir()},Seconds=time.time()-began);(MODEL/'seed-result.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='Files'}),flush=True)
if __name__=='__main__':main()
