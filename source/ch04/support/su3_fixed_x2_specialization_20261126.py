"""Fixed-radius specialization with a complete exact original-coordinate lift."""
from fractions import Fraction as F


def specialize_fixed_k(problem,x2,direction):
    from su3_full_20261121.vendor.bfss import sdp
    assert direction in ('lower','upper')
    sign=1 if direction=='lower' else -1
    fixed_value=27*F(x2);a=sdp._aff(problem.observables['R2'])
    pivot=min(a[1],key=lambda k:(a[1][k][1]!=0,k))
    inv=sdp.qinv(a[1][pivot])
    expr=(sdp.qmul(sdp.qadd((fixed_value,F(0)),(-a[0][0],-a[0][1])),inv),
          {k:sdp.qmul((-q[0],-q[1]),inv) for k,q in a[1].items() if k!=pivot})
    fixed=sdp.specialize(problem,{'T':F(sign,27)},{'R2':fixed_value})
    assert len(fixed.blocks)==len(problem.blocks)
    indices=[int(n[1:]) for n in fixed.coordinates]
    assert indices==[i for i in range(problem.dimension) if i!=pivot]
    ren={old:new for new,old in enumerate(indices)}
    def lift_affine(a):
        c,lin=sdp._substitute(sdp._aff(a),pivot,expr)
        assert set(lin)<=set(ren)
        return c,{ren[k]:q for k,q in lin.items()}
    assert lift_affine(problem.observables['R2'])==((fixed_value,F(0)),{})
    checked=0
    for original,(nr,actual) in zip(problem.blocks,fixed.blocks):
        n=len(original.rows);entries=[(i,j,lift_affine(re),lift_affine(im)) for i,j,re,im in original.entries]
        complex_=any(im[1] or im[0]!=sdp.ZERO for _,_,_,im in entries)
        assert nr==n*(2 if complex_ else 1)
        expected={}
        for i,j,re,im in entries:
            expected[i,j]=re
            if complex_:
                expected[n+i,n+j]=re
                if i!=j:expected[i,n+j]=sdp._neg(im);expected[j,n+i]=im
        assert expected==actual
        checked+=sum(1+len(a[1]) for a in actual.values())
    obj=lift_affine(problem.observables['T'])
    assert fixed.objective==(tuple(q*F(sign,27) for q in obj[0]),{k:tuple(q*F(sign,27) for q in v) for k,v in obj[1].items()})
    proof=dict(ExactFixedConstraintVerified=True,AllGramCoefficientsVerified=True,
        ObjectiveVerified=True,VerifiedCoefficients=checked,OriginalFormalDimension=problem.dimension,
        FreeDimension=len(indices),RetainedFormalCoordinates=indices,EliminatedFormalCoordinate=pivot,
        EliminatedExpression=expr,FixedX2=F(x2),FixedR2=fixed_value,Direction=direction,ObjectiveSign=sign,
        NoGramBlocksDropped=True,NoTraceCapAdded=True)
    return fixed,proof
