"""Index uncontracted generator factors for exact reverse Ward coefficients.

Only generator terms whose surviving factors occur in the requested output
are visited. All odd contact orders remain present, and the original exact
Moyal-Clifford product supplies every multiplicity and fermionic sign.
"""
import itertools
from collections import defaultdict
from fractions import Fraction
try:
    from .high_ward_reverse_functional import remove,submultisets
except ImportError:
    from high_ward_reverse_functional import remove,submultisets


class ReverseIndex:
    def __init__(self,generator,ward,principal_fastpath=False):
        ward.parity(generator)
        self.generator=generator;self.ward=ward;self.groups=defaultdict(lambda:defaultdict(list))
        self.principal_fastpath=principal_fastpath;self.principal_cache={}
        self.principal_eligible=bool(generator and ward.parity(generator)==1 and all(tuple(map(len,m)) in {(0,1,1),(2,0,1)} for m in generator))
        bars=[ward.B.action()[kind]['bar'] for kind in 'xpf']
        for mon,q in generator.items():
            if not any(q):continue
            for contracted in itertools.product(*(submultisets(seq) for seq in mon)):
                if sum(map(len,contracted))%2!=1:continue
                remaining=tuple(remove(seq,part) for seq,part in zip(mon,contracted))
                contacts=(tuple(bars[1][i] for i in contracted[1]),tuple(bars[0][i] for i in contracted[0]),tuple(bars[2][i] for i in contracted[2]))
                self.groups[tuple(map(len,remaining))][remaining].append((mon,contacts))
        if principal_fastpath and self.principal_eligible:self.prepare_principal(Fraction(1,3))

    def prepare_principal(self,hbar=Fraction(1,3)):
        if hbar not in self.principal_cache:
            try:from .high_ward_principal_pullback import PrincipalPullback
            except ImportError:from high_ward_principal_pullback import PrincipalPullback
            self.principal_cache[hbar]=PrincipalPullback(self.generator,self.ward,hbar)
        return self.principal_cache[hbar]

    def coefficient(self,output,source_grade,hbar=Fraction(1,3)):
        if any(tuple(sorted(seq))!=tuple(seq) for seq in output) or len(set(output[2]))!=len(output[2]):
            raise ValueError('Output monomial is not canonical')
        if self.principal_fastpath and self.principal_eligible and self.ward.weight(output)==sum(w*n for w,n in zip((2,4,3),source_grade))+1:
            return self.prepare_principal(hbar).coefficient(output,source_grade)
        candidates=defaultdict(set)
        for grade,by_remaining in self.groups.items():
            if any(n>len(seq) for seq,n in zip(output,grade)):continue
            choices=[sorted(set(itertools.combinations(seq,n))) for seq,n in zip(output,grade)]
            for remaining in itertools.product(*choices):
                entries=by_remaining.get(remaining)
                if not entries:continue
                rest=tuple(remove(seq,part) for seq,part in zip(output,remaining))
                for mon,contacts in entries:
                    if tuple(len(a)+len(b) for a,b in zip(rest,contacts))!=tuple(source_grade):continue
                    candidate=tuple(tuple(sorted(a+b)) for a,b in zip(rest,contacts))
                    if len(set(candidate[2]))==len(candidate[2]):candidates[mon].add(candidate)
        out={};W=self.ward
        for mon,preimages in candidates.items():
            for preimage in preimages:
                value=W.product({mon:self.generator[mon]},{preimage:W.P.ONE},bracket=True,hbar=hbar).get(output,W.P.ZERO)
                W.P.addto(out,preimage,value)
        return W.P.clean(out)


_CACHE={}
def reverse_functional(generator,output,source_grade,ward,hbar=Fraction(1,3)):
    key=id(generator),id(ward)
    index=_CACHE.get(key)
    if index is None:
        if len(_CACHE)>=32:_CACHE.clear()
        index=ReverseIndex(generator,ward);_CACHE[key]=index
    assert index.generator is generator
    return index.coefficient(output,source_grade,hbar)
