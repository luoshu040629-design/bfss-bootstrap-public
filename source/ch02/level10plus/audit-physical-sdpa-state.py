"""Cheap direct state check before expensive native reconstruction and audits."""
import argparse,hashlib,json,re,time
from decimal import Decimal,localcontext
from pathlib import Path
ZERO=Decimal(0)
def read_matrix(path):
 raw=Path(path).read_bytes();words=raw.split();a,b=map(int,words[:2]);v=[Decimal(x.decode()) for x in words[2:]]
 assert len(v)==a*b and all(x.is_finite() for x in v)
 return a,b,v,hashlib.sha256(raw).hexdigest()
def check(model,work):
 model=Path(model);work=Path(work);seal=json.loads((model/'result.json').read_text());direction=work.name;assert direction in ['lower','upper']
 assert seal['Passed'] and seal.get('ObjectiveScaleExactPowerTwo',0)==0 and not seal.get('FreeCoordinateScalePowerTwo')
 precision=390
 if (work/'sdpb-command.json').exists():
  command=json.loads((work/'sdpb-command.json').read_text());bits=int(command[command.index('--precision')+1]);precision=390 if bits<=1024 else max(390,(bits*30103+99999)//100000+120)
 with localcontext() as ctx:
  ctx.prec=precision;started=time.time();dims=seal['SolverPSDBlockDimensions'];a,b,x,sha=read_matrix(work/'out/x.txt');assert a==seal['ReducedSDPBVariables'] and b==1
  hashes={'x.txt':sha};X=[];Y=[];G=[]
  for i,n in enumerate(dims):
   aa,bb,u,hu=read_matrix(work/'out'/('X_matrix_%d.txt'%i));cc,dd,v,hv=read_matrix(work/'out'/('Y_matrix_%d.txt'%i));assert aa==bb==cc==dd==n
   X.append(u);Y.append(v);G.append([ZERO]*(n*n));hashes['X_matrix_%d.txt'%i]=hu;hashes['Y_matrix_%d.txt'%i]=hv
  fi_y=[ZERO]*(len(x)+1);h=hashlib.sha256();entries=0
  with Path(seal['SDPA'][direction]['Path']).open('rb') as f:
   header=[next(f) for unused in range(5)]
   for line in header:h.update(line)
   m=re.search(r'sdpb.objectiveConst\s+([^\s"\n]+)',header[0].decode());c0=Decimal(m.group(1)) if m else ZERO
   assert int(header[1])==len(x) and int(header[2])==len(dims)
   c=[Decimal(v.decode()) for v in header[4].split()];assert len(c)==len(x)
   for line in f:
    h.update(line);index,block,i,j,value=line.split();index,block,i,j=map(int,[index,block,i,j]);value=Decimal(value.decode());block-=1;i-=1;j-=1;n=dims[block]
    assert 0<=index<=len(x) and 0<=i<=j<n
    weight=Y[block][i*n+j]+Y[block][j*n+i] if i!=j else Y[block][i*n+j];fi_y[index]+=value*weight
    contribution=value*x[index-1] if index else -value;G[block][i*n+j]+=contribution
    if i!=j:G[block][j*n+i]+=contribution
    entries+=1
  assert h.hexdigest()==seal['SDPA'][direction]['SHA256']
  residual=[a-b for a,b in zip(c,fi_y[1:])];P=c0+sum((a*b for a,b in zip(c,x)),ZERO);D=c0+fi_y[0]
  blocks=[sum((a*b for a,b in zip(u,v)),ZERO) for u,v in zip(X,Y)];trace=sum(blocks,ZERO);gtrace=sum((a*b for u,v in zip(G,Y) for a,b in zip(u,v)),ZERO);rx=sum((a*b for a,b in zip(x,residual)),ZERO)
  absolutecomp=sum(map(abs,blocks),ZERO);weighted=sum((abs(a*b) for a,b in zip(x,residual)),ZERO);perror=max(abs(a-b) for u,v in zip(G,X) for a,b in zip(u,v));derror=max(map(abs,residual));primalweighted=sum((abs((a-b)*c) for u,v,w in zip(G,X,Y) for a,b,c in zip(u,v,w)),ZERO)
  symmetry=max(abs(v[i*n+j]-v[j*n+i]) for blocks in [X,Y] for n,v in zip(dims,blocks) for i in range(n) for j in range(n));identity=abs(P-D-gtrace-rx);tolerance=Decimal('1e-8')
  checks=dict(AbsoluteGap=abs(P-D)<=tolerance,AbsoluteWeightedDualResidual=weighted<=tolerance,AbsoluteBlockComplementarity=absolutecomp<=tolerance,AbsoluteWeightedPrimalResidual=primalweighted<=tolerance,PrimalResidual=perror<=Decimal('1e-30'),DualResidual=derror<=Decimal('1e-30'),Symmetry=symmetry<=Decimal('1e-30'),ContractionIdentity=identity<=Decimal('1e-50'))
  result=dict(Passed=all(checks.values()),Checks=checks,Scope='SDPA input and synchronized output state only; original native model audit still required',InputSHA256=h.hexdigest(),TextHashes=hashes,Entries=entries,PrimalObjective=str(P),DualObjective=str(D),PhysicalAbsoluteGap=str(abs(P-D)),SignedGap=str(P-D),AbsoluteWeightedDualResidual=str(weighted),AbsoluteWeightedPrimalResidual=str(primalweighted),AbsoluteBlockComplementaritySum=str(absolutecomp),Complementarity=str(trace),ResidualDotX=str(rx),PrimalResidual=str(perror),DualResidual=str(derror),SymmetryResidual=str(symmetry),ContractionIdentityError=str(identity),MaxAbsCoordinate=str(max(map(abs,x))),GateTolerance='1e-8',PrecisionDigits=390,Seconds=time.time()-started)
  result['PrecisionDigits']=precision;path=work/'physical-state-audit.json';tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(result,indent=2));tmp.replace(path);return result
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--case',required=True);p.add_argument('--attempt',required=True);p.add_argument('--direction',choices=['lower','upper'],required=True);args=p.parse_args();r=Path(__file__).resolve().parent
 print(json.dumps(check(r/'next/sdp-cases'/args.case,r/'next/sdp-runs'/args.case/args.attempt/args.direction)))
