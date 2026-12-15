"""Independent canonical star-product checks for the top-order factorization."""
from fractions import Fraction as F
from source.ch04.full_color_rotation import ward as W
try:from .high_ward_boundary_kernel import split_ward
except ImportError:from high_ward_boundary_kernel import split_ward

def canonical_cases():
    x=next(i for i,j in enumerate(W.B.action()['x']['bar']) if i==j)
    f=0;fb=W.B.action()['f']['bar'][0]
    fs=tuple(sorted({f,fb,2,3}))[:3]
    assert len(fs)==3
    generator={((x,x),(),(f,)):W.P.ONE,
               ((),(x,),(fb,)):(F(1),F(2),F(1),F(-1))}
    def poly(a,b,fermions=()):return {((x,)*a,(x,)*b,tuple(sorted(fermions))):W.P.ONE}
    cases=[(poly(5,0),poly(3,0,(fb,))),
           (poly(3,1),poly(0,0,fs)),
           (poly(1,2),poly(1,1,(fb,))),
           (poly(2,0,(f,fb)),poly(0,0,fs)),
           (poly(0,1,(f,fb)),poly(0,0,fs))]
    for left,right in cases:
        value=split_ward(generator,left,right,W)
        direct=W.product(generator,W.product(W.dagger(left),right),bracket=True)
        assert value==direct,'Boundary split lost a canonical contact or adjoint sign'
    return len(cases)

