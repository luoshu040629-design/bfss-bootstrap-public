"""Independent decimal replay of all lifted equalities and dual stationarity."""
import argparse,hashlib,json,os,time
from decimal import Decimal as D,getcontext
from functools import lru_cache
from pathlib import Path
ROOT=Path(__file__).resolve().parent;MODEL=ROOT/'model';getcontext().prec=800
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,d):Path(p).write_text(json.dumps(d,indent=2))
@lru_cache(maxsize=131072)
def coeff(a):return sum((D(n)/D(q))*radical(d) for d,n,q in a)
@lru_cache(maxsize=4096)
def radical(d):return D(d).sqrt()
def val(a):return coeff(tuple(tuple(t) for t in a))
def terms(row,y):return sum((val(a)*y[j] for j,a in row),D(0))
def affine(row,y):return val(row['Constant'])+sum((val(a)*y[j] for j,a in zip(row['Indices'],row['Coefficients'])),D(0))
def reconstruct(work):
    began=time.time();c=read(MODEL/'coordinates.json');raw=read(work/'free-coordinates.json');assert raw['Indices']==c['OriginalFreeCoordinateIndices'];y=dict(zip(raw['Indices'],map(D,raw['Values'])));y[0]=D(1);full=dict(y)
    with (ROOT/'exact/native-map.jsonl').open() as f:
        for ordinal,l in enumerate(f):
            d=json.loads(l);j=d['OriginalCoordinate'];assert j not in full;full[j]=terms(d['Terms'],y)
            if ordinal%1000==0:dump(work/'reconstruction-progress.json',dict(PivotRows=ordinal+1,Seconds=time.time()-began))
    count=read(ROOT/'lifted/coordinate-map.json')['Columns'];assert set(full)==set(range(count+1));dump(work/'compact-values.json',dict(Indices=list(range(count+1)),Values=[str(full[j]) for j in range(count+1)],FreeInputSHA256=sha(work/'free-coordinates.json'),MapSHA256=sha(ROOT/'exact/native-map.jsonl'),PrecisionDigits=800,Seconds=time.time()-began))
def equality(work,rank,parts):
    began=time.time();d=read(work/'compact-values.json');y=dict(zip(d['Indices'],map(D,d['Values'])));maximum=D(0);total=0;worst=None
    with (ROOT/'lifted/equations.jsonl').open() as f:
        for ordinal,l in enumerate(f):
            if ordinal%parts!=rank:continue
            row=json.loads(l);r=abs(affine(row,y));total+=1
            if r>maximum:maximum=r;worst=ordinal+1
    cm=read(ROOT/'lifted/coordinate-map.json');native={original:y[compact] for original,compact in cm['OriginalToCompact']};x=y[cm['X']];nonlinear=D(0);nonlinear_count=0
    for k in range(rank,157,parts):
        with (ROOT/'poly'/('part-{:03d}-equations.jsonl'.format(k))).open() as f:
            for l in f:
                row=json.loads(l);residual=abs(sum((affine(a,native)*(x**degree) for degree,a in row['Powers']),D(0)));nonlinear=max(nonlinear,residual);nonlinear_count+=1
    out=dict(Passed=maximum<=D('1e-7'),Rank=rank,Parts=parts,RowsChecked=total,MaximumAbsoluteResidual=str(maximum),WorstEquation=worst,OriginalNonlinearSourceRows=nonlinear_count,OriginalNonlinearMaximumAbsoluteResidual=str(nonlinear),OriginalNonlinearEquationsPassed=nonlinear<=D('1e-7'),CompactValuesSHA256=sha(work/'compact-values.json'),InputSHA256=sha(ROOT/'lifted/equations.jsonl'),PrecisionDigits=800,Seconds=time.time()-began);dump(work/'audit'/('equality-{:03d}.json'.format(rank)),out);assert out['Passed'],out
def validate(work,parts):
    candidate=read(work/'candidate-result.json');seal=read(MODEL/'result.json');assert candidate['SolverExitedSuccessfully'] and candidate['Termination']=='found primal-dual optimal solution';assert candidate['InputSHA256']==seal['SDPA']['SHA256']==sha(seal['SDPA']['Path'])
    eq=[read(work/'audit'/('equality-{:03d}.json'.format(k))) for k in range(parts)];assert all(d['Passed'] and d['CompactValuesSHA256']==sha(work/'compact-values.json') for d in eq);assert sum(d['RowsChecked'] for d in eq)==read(ROOT/'lifted/result.json')['Equations']
    psd=[read(work/'audit'/('psd-{:03d}.json'.format(k))) for k in range(len(seal['Blocks']))];assert all(d['Passed'] and d['CompactValuesSHA256']==sha(work/'compact-values.json') and d['ModelSealSHA256']==sha(MODEL/'result.json') for d in psd)
    coords=read(MODEL/'coordinates.json');free=coords['OriginalFreeCoordinateIndices'];values=read(work/'free-coordinates.json');assert values['Indices']==free;y=dict(zip(free,map(D,values['Values'])));y[0]=D(1);active=coords.get('ActiveObjective',coords['Objectives']['x']);objective={j:val(v) for j,v in active};gradient={j:objective.get(j,D(0)) for j in free};constant=D(0);traces=[];solver_number=0;scale=D(2)**seal['ObjectiveScaleExactPowerTwo']
    for block,proof in enumerate(seal['Blocks']):
        n=proof['Dimension']
        if not n:continue
        source=Path(proof['Path']);assert sha(source)==proof['SHA256'];path=work/'out'/('Y_matrix_{}.txt'.format(solver_number));assert sha(path)==psd[block]['DualStateSHA256'];raw=path.read_text().split();assert list(map(int,raw[:2]))==[n,n] and len(raw)==n*n+2;z=[D(v)/scale for v in raw[2:]];trace=D(0)
        with source.open() as f:
            next(f)
            for l in f:
                d=json.loads(l);i,j=d['I']-1,d['J']-1;mult=z[i*n+j]*(1 if i==j else 2);entry=D(0)
                for coordinate,a in d['Terms']:
                    v=val(a);entry+=v*y[coordinate]
                    if coordinate:gradient[coordinate]-=v*mult
                    else:constant+=v*mult
                trace+=entry*mult
        traces.append(abs(trace));solver_number+=1
    primal=terms(active,y);xvalue=terms(coords['Objectives']['x'],y);dual=objective.get(0,D(0))-constant;metrics=dict(StationarityMaximumAbsoluteResidual=max(map(abs,gradient.values())),StationarityWeightedResidualAbsoluteSum=sum((abs(v*y[j]) for j,v in gradient.items()),D(0)),AbsoluteDualityGap=abs(primal-dual),ComplementarityAbsoluteTraceSum=sum(traces,D(0)),DifferenceFromSDPBDual=abs(dual-D(candidate.get('ObjectiveDualCandidate',candidate.get('RelaxedX2DualBoundCandidate')))),EqualityMaximumAbsoluteResidual=max(D(d['MaximumAbsoluteResidual']) for d in eq));passed=all(v<=D('1e-7') for v in metrics.values());s=terms(coords['Observables'][str(coords['Square'])],y);K=terms(coords['Objectives']['K'],y);square_gap=s-xvalue*xvalue;mapping=dict(coords['OriginalToCompact']);product_gaps=[]
    for original,product in coords['Products']:
        m=terms(coords['Observables'][str(mapping[original])],y);u=terms(coords['Observables'][str(product)],y);product_gaps.append(dict(OriginalCoordinate=original,AbsoluteGap=str(abs(u-xvalue*m)),RelativeGap=str(abs(u-xvalue*m)/max(D(1),abs(u),abs(xvalue*m)))))
    rankone=abs(square_gap)<=D('1e-7') and all(D(d['AbsoluteGap'])<=D('1e-7') for d in product_gaps)
    assert sum(d['OriginalNonlinearSourceRows'] for d in eq)==read(ROOT/'lifted/result.json')['OriginalEquations'];nonlinear_max=max(D(d['OriginalNonlinearMaximumAbsoluteResidual']) for d in eq)
    result=dict(Passed=passed,Model='native9 joint square relaxation',RelaxedX2LowerBound=str(dual),RelaxedX2Primal=str(xvalue),KAtRelaxedTip=str(K),SquareMoment=str(s),SquareGap=str(square_gap),ProductGaps=product_gaps,RankOneConsistentAt1e7=rankone,Metrics={k:str(v) for k,v in metrics.items()},AllLiftedEqualitiesChecked=True,AllOriginalLiftedGramAndLocalizerPSDChecksPassed=True,AllDualPSDChecksPassed=True,PSDPrecisionDigits=[600,800],NumericalAcceptanceThreshold='1e-7',ExactOrIntervalCertificate=False,PhysicalCurveClosureProved=False,OriginalNonlinearMaximumAbsoluteResidual=str(nonlinear_max),OriginalNonlinearRowsChecked=sum(d['OriginalNonlinearSourceRows'] for d in eq),PhysicalPrimalVerifiedNumerically=nonlinear_max<=D('1e-7'),ModelSealSHA256=sha(MODEL/'result.json'),CandidateSHA256=sha(work/'candidate-result.json'))
    kind=coords.get('ObjectiveType','xmin');result.update(ObjectiveType=kind,ObjectiveLowerBound=str(dual),ObjectivePrimal=str(primal))
    if 'ExtraSquareCoordinate' in coords:result['KSquareGap']=str(terms(coords['Observables'][str(coords['ExtraSquareCoordinate'])],y)-K*K)
    if kind!='xmin':
        result.pop('RelaxedX2LowerBound');result['KBound']=str(-dual if kind=='Kupper' else dual);result['KBoundDirection']='upper' if kind=='Kupper' else 'lower'
    dump(work/'validated-result.json',result);print(json.dumps(result),flush=True);assert passed
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['reconstruct','equality','validate']);p.add_argument('--attempt',default='xmin');p.add_argument('--rank',type=int);p.add_argument('--parts',type=int,default=24);a=p.parse_args();work=ROOT/'solves'/a.attempt;(work/'audit').mkdir(exist_ok=True);rank=a.rank if a.rank is not None else int(os.environ.get('SLURM_PROCID','0'))
    if a.mode=='reconstruct':reconstruct(work)
    elif a.mode=='equality':equality(work,rank,a.parts)
    else:validate(work,a.parts)
