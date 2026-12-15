"""Exact local supercharge action on the cached rows of weight at most ten.

For a BFSS Q of type P*psi + X*X*psi, a three-contact term requires a
multiplier containing P^2*psi, of weight at least eleven. Thus its action
on the existing rows is exactly the first-order graded derivation. Star
products used afterwards still include every quantum contact channel.
"""
from collections import Counter,defaultdict
from fractions import Fraction


class RowSuperderivation:
    def __init__(self,generator,ward,hbar=Fraction(1,3)):
        if ward.parity(generator)!=1:raise ValueError('An odd supercharge is required')
        allowed={(0,1,1),(2,0,1)}
        if any(tuple(map(len,m)) not in allowed for m in generator):
            raise ValueError('Expected the BFSS supercharge polynomial')
        self.generator=generator;self.W=ward;self.hbar=hbar;self.actions={}
        self.by_primitive=defaultdict(dict)
        bars=[ward.B.action()[k]['bar'] for k in 'xpf']
        for mon,q in generator.items():
            for kind,sequence in enumerate(mon):
                target=1-kind if kind<2 else 2
                for physical in set(sequence):
                    self.by_primitive[target,bars[kind][physical]][mon]=q

    def primitive(self,kind,physical):
        key=kind,physical
        if key not in self.actions:
            mon=[(),(),()];mon[kind]=(physical,)
            self.actions[key]=self.W.product(self.by_primitive.get(key,{}),
                {tuple(mon):self.W.P.ONE},bracket=True,hbar=self.hbar)
        return self.actions[key]

    def apply(self,poly):
        W=self.W;W.parity(poly)
        if any(W.weight(mon)>10 for mon in poly):
            raise ValueError('Rows above weight ten require additional quantum terms')
        out={}
        for mon,q in poly.items():
            for kind in (0,1):
                for physical,count in Counter(mon[kind]).items():
                    rest=list(mon);seq=list(mon[kind]);seq.remove(physical);rest[kind]=tuple(seq)
                    for dmon,dq in self.primitive(kind,physical).items():
                        W.P.term(out,dmon[0]+rest[0],dmon[1]+rest[1],dmon[2]+rest[2],
                                 coefficient=tuple(count*v for v in W.P.qmul(dq,q)))
            for position,physical in enumerate(mon[2]):
                rest=(mon[0],mon[1],mon[2][:position]+mon[2][position+1:])
                for dmon,dq in self.primitive(2,physical).items():
                    W.P.term(out,dmon[0]+rest[0],dmon[1]+rest[1],dmon[2]+rest[2],
                             coefficient=tuple((-1)**position*v for v in W.P.qmul(dq,q)))
        out=W.P.clean(out)
        assert all(W.weight(mon)<=11 for mon in out)
        return out


def gram_defect(generator,left,right,ward,hbar=Fraction(1,3)):
    """Use physical Q-dagger on the left; no CG phase is guessed."""
    if ward.parity(left)==ward.parity(right):raise ValueError('Opposite row parities are required')
    action=RowSuperderivation(generator,ward,hbar)
    adjoint_action=RowSuperderivation(ward.dagger(generator),ward,hbar)
    a=ward.product(ward.dagger(adjoint_action.apply(left)),right,hbar=hbar)
    b=ward.product(ward.dagger(left),action.apply(right),hbar=hbar)
    return ward.P.linear([(1,a),(-1,b)])
