"""Independent direct evaluation of a sparse Q(sqrt(2)) coefficient archive."""
from fractions import Fraction
import numpy as np

def verify_residue(pairs,shape,residue,prime):
    expected=[np.zeros(shape,dtype=np.int64) for _ in range(2)]
    inverse={}
    for (i,j),value in pairs.items():
        assert 0<=i<shape[0] and 0<=j<shape[1] and len(value)==2
        for part,f in enumerate(value):
            assert isinstance(f,Fraction)
            if f.denominator not in inverse:inverse[f.denominator]=pow(f.denominator,-1,prime)
            expected[part][i,j]=(f.numerator%prime)*inverse[f.denominator]%prime
    assert all(a.shape==shape and np.issubdtype(a.dtype,np.integer) for a in residue)
    return all(np.array_equal(a,b) for a,b in zip(expected,residue))
