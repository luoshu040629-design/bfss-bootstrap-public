"""Exact full-rank modular certificate, with exact coefficient fallback.

Full rank of a stack of affine evaluations modulo a good split prime proves
the common kernel over Q(sqrt(2)) is zero. Rank deficiency is never accepted
as a kernel proof: that case uses the original exact algorithm.
"""
from functools import lru_cache
from flint import nmod_mat
from exact_qsqrt2 import split_prime
from build_radial_sdp import kernel as original_kernel
from fermionic_kinematics import Q2,ZERO,plus


def kernel(matrices):
    n=len(matrices[0])
    if not n:return [],[]
    p,root=split_prime(2**30)
    @lru_cache(maxsize=100000)
    def residue(a):return a.mod(p,root)
    stack=[]
    for seed in (17,43,101):
        @lru_cache(maxsize=None)
        def weight(j):return 1 if j==-1 else (((j*1103515245+12345+seed*2654435761)^((j+seed)<<7))%17-8)
        evaluations=[]
        for mat in matrices:
            vals=[]
            for row in mat:
                for r in row:
                    value=sum(residue(a)*weight(j) for j,a in r.items())%p
                    vals.append(value)
            evaluations.extend(vals)
        stack.extend(evaluations)
        rank=nmod_mat(len(stack)//n,n,stack,p).rank()
        if rank==n:
            print('MODULAR_COMMON_KERNEL_ZERO',n,p,seed,flush=True)
            return [],[]
    # A few exact evaluated matrices propose a kernel; every original affine
    # coefficient is replayed before accepting it. This often avoids millions
    # of redundant coefficient equations in a rank-deficient pencil.
    evaluated=[]
    for seed in (17,43):
        @lru_cache(maxsize=None)
        def weight(j):return 1 if j==-1 else (((j*1103515245+12345+seed*2654435761)^((j+seed)<<7))%17-8)
        for mat in matrices:
            numeric=[]
            for row in mat:
                values=[sum((a*Q2(weight(j)) for j,a in r.items()),ZERO) for r in row]
                numeric.append([{-1:v} if v else {} for v in values])
            evaluated.append(numeric)
        free,vec=original_kernel(evaluated)
        verified=True
        for v in vec:
            for mat in matrices:
                for row in mat:
                    residual={}
                    for j,a in v.items():plus(residual,row[j],a)
                    if residual:verified=False;break
                if not verified:break
            if not verified:break
        if verified:
            print('EVALUATED_KERNEL_EXACT_COEFFICIENT_REPLAY',n,len(free),p,flush=True)
            return free,vec
    print('EXACT_COMMON_KERNEL_FALLBACK',n,rank,flush=True)
    return original_kernel(matrices)
