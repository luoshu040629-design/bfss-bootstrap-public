"""Structured rational reconstruction, with a final prime unused in candidate selection.

This changes only the exact candidate-generation algorithm. Passing modular
checks is not an exact operator-identity proof or a physical Ward-domain proof.
"""
import math
from collections import Counter
from fractions import Fraction as F
import numpy as np

def balanced(x,m):
    if x==0:return F(0)
    bound=math.isqrt(m//2);r0,r1,s0,s1=m,int(x),0,1
    while r1>bound:
        q=r0//r1;r0,r1=r1,r0-q*r1;s0,s1=s1,s0-q*s1
    if not s1 or abs(s1)>bound:return None
    value=F(r1,s1)
    return value if math.gcd(value.denominator,m)==1 and (value.numerator-value.denominator*x)%m==0 else None

def select_candidates(res,primes,rounds=16,return_pending=False):
    """Use every input prime for selection; caller withholds another fresh prime."""
    assert len(res)==len(primes)>=2
    shape=res[0][0].shape;assert len(shape)==2
    assert all(a.shape==shape for r in res for a in r)
    assert all(math.gcd(a,b)==1 for i,a in enumerate(primes) for b in primes[:i])
    modulus=math.prod(primes[:-1]);weights=[(modulus//q)*pow(modulus//q,-1,q) for q in primes[:-1]]
    internal=primes[-1];rows,cols=shape
    mask=np.any([a!=0 for r in res for a in r],axis=0)
    col=[[1]*cols for _ in range(2)];row=[[1]*rows for _ in range(2)];glob=[1,1]
    col_seeds=[[Counter() for _ in range(cols)] for _ in range(2)]
    row_seeds=[[Counter() for _ in range(rows)] for _ in range(2)]
    chosen={};pending={};known=0
    def register(key,value):
        i,c,part=key;chosen[key]=value;d=value.denominator
        col[part][c]=math.lcm(col[part][c],d);row[part][i]=math.lcm(row[part][i],d);glob[part]=math.lcm(glob[part],d)
        if value:
            col_seeds[part][c][d]+=1;row_seeds[part][i][d]+=1
    def matches(value,values):
        return all(math.gcd(value.denominator,q)==1 and (value.numerator-value.denominator*v)%q==0 for q,v in zip(primes,values))
    for i,c in np.argwhere(mask):
        i,c=int(i),int(c)
        for part in range(2):
            values=tuple(int(r[part][i,c]) for r in res)
            x=sum(v*w for v,w in zip(values[:-1],weights))%modulus
            candidate=balanced(x,modulus);key=(i,c,part)
            if candidate is not None and matches(candidate,values):register(key,candidate);known+=1
            else:pending[key]=(x,values)
    initial=len(pending);history=[]
    for iteration in range(rounds):
        resolved=[];ambiguous=0
        for key,(x,values) in pending.items():
            i,c,part=key
            denominators={col[part][c],row[part][i],glob[part],
                math.lcm(col[0][c],col[1][c]),math.lcm(row[0][i],row[1][i]),math.lcm(glob[0],glob[1])}
            # A full row/column LCM can be much larger than the denominator
            # needed here. Try frequent individual denominators after the
            # first sweep, without consulting the final verification prime.
            if iteration:
                for p in range(2):
                    limit=8 if iteration<4 else None
                    denominators.update(d for d,_ in col_seeds[p][c].most_common(limit))
                    denominators.update(d for d,_ in row_seeds[p][i].most_common(limit))
            if iteration>=5:
                seeds=set()
                for p in range(2):
                    seeds.update(d for d,_ in col_seeds[p][c].most_common(16))
                    seeds.update(d for d,_ in row_seeds[p][i].most_common(16))
                seeds=sorted(seeds)
                denominators.update(math.lcm(a,b) for n,a in enumerate(seeds) for b in seeds[:n])
            candidates=set()
            for d in denominators:
                if math.gcd(d,modulus)!=1:continue
                numerator=x*d%modulus
                if numerator>modulus//2:numerator-=modulus
                candidate=F(numerator,d)
                if matches(candidate,values):candidates.add(candidate)
                # An inferred denominator may contain only part of the true
                # denominator. Reconstruct the remaining rational factor too.
                scaled=balanced((x*d)%modulus,modulus)
                if scaled is not None:
                    candidate=scaled/d
                    if matches(candidate,values):candidates.add(candidate)
            if len(candidates)==1:
                register(key,next(iter(candidates)));resolved.append(key)
            elif len(candidates)>1:ambiguous+=1
        for key in resolved:del pending[key]
        history.append(dict(Round=iteration+1,Resolved=len(resolved),Remaining=len(pending),Ambiguous=ambiguous))
        if not resolved and iteration>=5:break
    pairs={}
    for (i,c,part),value in chosen.items():
        if value:pairs.setdefault((i,c),[F(0),F(0)])[part]=value
    pairs={key:tuple(value) for key,value in pairs.items()}
    stats=dict(SelectionPrimes=len(primes),TrainingModulusBits=modulus.bit_length(),
        BalancedComponents=known,InitiallyUnresolved=initial,Unresolved=len(pending),
        CommonDenominatorRecovered=initial-len(pending),Refinement=history,
        MaximumCandidateBits=max((max(abs(v.numerator).bit_length(),v.denominator.bit_length()) for pair in pairs.values() for v in pair),default=0),
        UnresolvedExamples=[dict(Row=i,Column=c,Part=p) for i,c,p in list(pending)[:12]])
    return (pairs,stats,set(pending)) if return_pending else (pairs,stats)

def verify_fresh(pairs,shape,fresh,prime,unresolved=()):
    """The fresh residues never enter candidate selection or denominator inference."""
    assert all(a.shape==shape for a in fresh)
    support=np.any([a!=0 for a in fresh],axis=0)
    failures=[];count=0;mismatches=0;outside=0;maximum_matched=0;unresolved=set(unresolved)
    for i,c in np.argwhere(support):
        key=(int(i),int(c))
        if key not in pairs:
            for part in range(2):
                if fresh[part][i,c] and (int(i),int(c),part) not in unresolved:
                    outside+=1
                    if len(failures)<12:failures.append(dict(Row=int(i),Column=int(c),Part=part,Issue='fresh nonzero outside reconstructed support'))
    for (i,c),pair in pairs.items():
        for part,value in enumerate(pair):
            if (i,c,part) in unresolved:continue
            count+=1
            if math.gcd(value.denominator,prime)!=1 or (value.numerator-value.denominator*int(fresh[part][i,c]))%prime:
                mismatches+=1
                if len(failures)<12:failures.append(dict(Row=i,Column=c,Part=part,Issue='fresh coefficient mismatch'))
            else:maximum_matched=max(maximum_matched,abs(value.numerator).bit_length(),value.denominator.bit_length())
    return dict(Passed=not failures and not unresolved,ResolvedComponentsPassed=not failures,
        CheckedComponents=count,MismatchedComponents=mismatches,FreshOnlyNonzeroComponents=outside,
        UnresolvedComponents=len(unresolved),MaximumMatchedCandidateBits=maximum_matched,Failures=failures)

def reconstruct(res,primes):
    assert len(res)==len(primes)>=3
    pairs,stats,pending=select_candidates(res[:-1],primes[:-1],return_pending=True)
    fresh=verify_fresh(pairs,res[0][0].shape,res[-1],primes[-1],pending)
    return pairs,dict(Complete=stats['Unresolved']==0 and fresh['Passed'],Selection=stats,Fresh=fresh,
                     FreshPrimeIndex=len(primes)-1,ExactOperatorIdentitiesProven=False,PhysicalWardAdmissionProven=False)
