"""Remove a common dual residual using the stored initial and final iterates.
Every extrapolated dual matrix must pass fresh PSD and stationarity audits.
"""
import argparse,hashlib,json,os
from decimal import Decimal as D,getcontext
from functools import lru_cache
from pathlib import Path
ROOT=Path(__file__).resolve().parent;MODEL=ROOT/'model';getcontext().prec=800
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,d):Path(p).write_text(json.dumps(d,indent=2))
@lru_cache(maxsize=131072)
def coeff(a):return sum(D(n)/D(q)*radical(d) for d,n,q in a)
@lru_cache(maxsize=4096)
def radical(d):return D(d).sqrt()
def link(source,target):
    target.parent.mkdir(parents=True,exist_ok=True);assert not target.exists();os.link(str(source),str(target));assert sha(source)==sha(target)
p=argparse.ArgumentParser();p.add_argument('--source',default='xmin');p.add_argument('--target',default='xmin-extrapolated');args=p.parse_args();source=ROOT/'solves'/args.source;target=ROOT/'solves'/args.target;assert not target.exists();seal=read(MODEL/'result.json');seed=read(MODEL/'seed-result.json');assert seed['Passed'] and seed['ModelSealSHA256']==sha(MODEL/'result.json');candidate=read(source/'candidate-result.json');assert candidate['Termination']=='found primal-dual optimal solution';coordinates=read(MODEL/'coordinates.json');free=coordinates['OriginalFreeCoordinateIndices'];objective={j:coeff(tuple(tuple(t) for t in v)) for j,v in coordinates.get('ActiveObjective',coordinates['Objectives']['x'])};scale=D(2)**seal['ObjectiveScaleExactPowerTwo'];states=[]
for state in [MODEL/'initial',source/'out']:
    gradient={j:objective.get(j,D(0)) for j in free};constant=D(0);matrices=[];solver=0
    for block in seal['Blocks']:
        n=block['Dimension']
        if not n:continue
        path=state/('Y_matrix_{}.txt'.format(solver));data=path.read_text().split();assert list(map(int,data[:2]))==[n,n] and len(data)==n*n+2;matrix=[D(v) for v in data[2:]];matrices.append(matrix)
        with Path(block['Path']).open() as f:
            next(f)
            for line in f:
                d=json.loads(line);i,j=d['I']-1,d['J']-1;mult=matrix[i*n+j]/scale*(1 if i==j else 2)
                for coordinate,terms in d['Terms']:
                    value=coeff(tuple(tuple(t) for t in terms))*mult
                    if coordinate:gradient[coordinate]-=value
                    else:constant+=value
        solver+=1
    states.append(dict(Gradient=gradient,Bound=objective.get(0,D(0))-constant,Matrices=matrices))
early,late=states;anchor=max(free,key=lambda j:abs(early['Gradient'][j]));ratio=late['Gradient'][anchor]/early['Gradient'][anchor];assert 0<ratio<D('0.01'),ratio;residual=max(abs(late['Gradient'][j]-ratio*early['Gradient'][j]) for j in free);target.mkdir();out=target/'out';out.mkdir();files=[]
for k,(n,a,b) in enumerate(zip(seal['PSDDimensions'],early['Matrices'],late['Matrices'])):
    values=[(y-ratio*x)/(1-ratio) for x,y in zip(a,b)];name='Y_matrix_{}.txt'.format(k);(out/name).write_text(str(n)+' '+str(n)+'\n'+'\n'.join(str(v) for v in values)+'\n');files.append(dict(Name=name,SeedSHA256=sha(MODEL/'initial'/name),FinalSHA256=sha(source/'out'/name),ExtrapolatedSHA256=sha(out/name)))
for name in ['free-coordinates.json','compact-values.json']:link(source/name,target/name)
for path in (source/'audit').glob('equality-*.json'):
    assert read(path)['Passed'];link(path,target/'audit'/path.name)
bound=(late['Bound']-ratio*early['Bound'])/(1-ratio);new=dict(candidate);new.update(ObjectiveDualCandidate=str(bound),PhysicalAbsoluteGap=str(abs(D(candidate.get('ObjectivePrimalCandidate',candidate['X2Candidate']))-bound)),SourceMethod='common dual residual extrapolation from the stored positive seed and final SDPB iterate',OriginalSolverCandidateSHA256=sha(source/'candidate-result.json'),NoSeparateSDPBOptimalTerminationClaim=True,RequiresFreshPSDAudit=True,AllIndependentAuditsPassed=False)
if seal.get('ObjectiveType','xmin')=='xmin':new['RelaxedX2DualBoundCandidate']=str(bound)
dump(target/'candidate-result.json',new)
proof=dict(Passed=True,CommonResidualRatio=str(ratio),AnchorFreeCoordinate=anchor,ResidualProportionalityMaximumAbsoluteError=str(residual),SeedCandidateDualBound=str(early['Bound']),FinalUnprocessedDualBound=str(late['Bound']),ExtrapolatedDualBound=str(bound),ExactInputSHA256=seal['SDPA']['SHA256'],OriginalPrimalPreservedByteExactly=True,FreshPSDAndAllStationarityChecksRequired=True,Files=files);dump(target/'extrapolation-proof.json',proof);print(json.dumps({k:v for k,v in proof.items() if k!='Files'}),flush=True)
