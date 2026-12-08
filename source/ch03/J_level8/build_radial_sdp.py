"""Build the exact finite moment SDP dual to polynomial time multipliers."""
import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path

from close_exact_dynamics import dec, enc, readgz, substitute
from eliminate_graded_kinematics import reduce_source, replay
from fermionic_kinematics import HERE, ONE, ZERO, Q2, field, plus, read


def combination(*terms):
    out={}
    for factor,row in terms:
        plus(out,row,factor)
    return out


def symmetric_sum(a,b,t):
    return [[combination((ONE,x),(t,y)) for x,y in zip(ar,br)] for ar,br in zip(a,b)]


def scale(a,s):
    return [[{k:s*v for k,v in row.items()} for row in line] for line in a]


def blocks(lines):
    return [sum(parts,[]) for line in lines for parts in zip(*line)]


def realify(entries,n):
    re=[[entries[i*n+j][0] for j in range(n)] for i in range(n)]
    im=[[entries[i*n+j][1] for j in range(n)] for i in range(n)]
    return blocks([[re,scale(im,-ONE)],[im,re]])


def upper_triangle(matrix):
    return [v for i,line in enumerate(matrix) for v in line[:i+1]]


def savegz(path,obj):
    tmp=path.with_suffix(".tmp.gz")
    with gzip.open(tmp,"wt",compresslevel=3) as f:
        json.dump(obj,f,separators=(",",":"))
    tmp.replace(path)


def kernel(matrices):
    n=len(matrices[0])
    rows=[]
    for mat in matrices:
        for line in mat:
            r={}
            for j,entry in enumerate(line):
                for k,v in entry.items():
                    r.setdefault(k,{})[j]=v
            rows.extend((row,ZERO) for row in r.values())
    mapping,report=reduce_source(rows,n)
    replay(rows,mapping)
    free=[j for j,row in enumerate(mapping) if row=={j:ONE}]
    return free,[{i:row[j] for i,row in enumerate(mapping) if j in row} for j in free]


def matvec(mat,x):
    return [combination(*[(v,row[k]) for k,v in x.items()]) for row in mat]


def radau(a,delta,c,k):
    # Congruence y -> x-sqrt(s)y in each Radau LMI puts T in its top-left.
    # Combine the two positive-weight Schur complements then change the
    # lower-block basis by the invertible weighted Vandermonde matrix.
    # Gauss-Radau quadrature integrates 1,s,...,s^(2m-2) exactly.
    m={1:2,3:3}[k]
    n=len(a)
    rows=[[None]*m for _ in range(m)]
    rows[0][0]=symmetric_sum(delta,c,Q2(2)/Q2(2**k))
    for i in range(1,m):
        rows[0][i]=rows[i][0]=scale(delta,ONE/Q2(i+1))
        for j in range(1,m):
            rows[i][j]=symmetric_sum(scale(a,ONE/Q2(i+j)),delta,ONE/Q2(i+j+1))
    return blocks(rows)




