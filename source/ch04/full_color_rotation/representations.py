"""Exact SU(3) adjoint and Spin(9) vector/spinor weight representations."""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import sympy as sp


def color():
    unit=lambda i,j:sp.eye(3)[:,i]*sp.eye(3)[j,:]
    matrices=[unit(0,1),unit(1,2),unit(0,2),unit(1,0),unit(2,1),unit(2,0),
              sp.diag(1,-1,0),sp.diag(1,1,-2)]
    weights=[(2,-1),(-1,2),(1,1),(-2,1),(1,-2),(-1,-1),(0,0),(0,0)]
    columns=sp.Matrix.hstack(*(sp.Matrix(m).reshape(9,1) for m in matrices))
    def action(generator):
        cols=[]
        for m in matrices:
            comm=generator*m-m*generator
            v=columns.gauss_jordan_solve(comm.reshape(9,1))[0]
            cols.append(v)
        return sp.Matrix.hstack(*cols)
    E=[action(matrices[0]),action(matrices[1])]
    F=[action(matrices[3]),action(matrices[4])]
    C=sp.Matrix([[(a*b).trace() for b in matrices] for a in matrices])
    H=sp.diag(*[(m.conjugate().T*m).trace() for m in matrices])
    return dict(weights=weights,E=E,F=F,C=C,H=H,cartan=sp.Matrix([[2,-1],[-1,2]]),
                basis=[[[str(v) for v in row] for row in m.tolist()] for m in matrices])


def vector():
    weights=[]
    for sign in (2,-2):
        for i in range(4):
            w=[0]*4;w[i]=sign;weights.append(tuple(w))
    weights.append((0,0,0,0))
    E=[]
    for i in range(3):
        e=sp.zeros(9);e[i,i+1]=1;e[4+i+1,4+i]=-1;E.append(e)
    e=sp.zeros(9);e[8,7]=1;e[3,8]=2;E.append(e)
    H=sp.diag(*([1]*8+[2]))
    F=[H.inv()*e.T*H for e in E]
    C=sp.zeros(9)
    for i in range(4):C[i,4+i]=C[4+i,i]=1
    C[8,8]=-2
    return dict(weights=weights,E=E,F=F,C=C,H=H,
                cartan=sp.Matrix([[2,-1,0,0],[-1,2,-1,0],[0,-1,2,-1],[0,0,-2,2]]))


def spinor():
    weights=[tuple(1 if bits>>i&1 else -1 for i in range(4)) for bits in range(16)]
    def creation(i):
        e=sp.zeros(16)
        for b in range(16):
            if not b>>i&1:
                sign=(-1)**((b&((1<<i)-1)).bit_count())
                e[b|(1<<i),b]=sign
        return e
    creators=[creation(i) for i in range(4)]
    E=[creators[i]*creators[i+1].T for i in range(3)]+[creators[3]]
    F=[e.T for e in E]
    rows=[]
    for e in E:
        for i,j in product(range(16),repeat=2):
            row=[0]*16
            row[15-j]+=e[15-j,i]
            row[i]+=e[15-i,j]
            if any(row):rows.append(row)
    null=sp.Matrix(rows).nullspace()
    assert len(null)==1
    coeff=null[0]/null[0][0]
    C=sp.zeros(16)
    for i in range(16):C[i,15-i]=coeff[i]
    return dict(weights=weights,E=E,F=F,C=C,H=sp.eye(16),cartan=vector()['cartan'])


def comm(a,b):
    return a*b-b*a


def verify(data):
    E,F,C,H=data['E'],data['F'],data['C'],data['H']
    assert C==C.T and C.det()!=0 and H.is_positive_definite
    cartans=[comm(e,f) for e,f in zip(E,F)]
    A=data['cartan']
    for i in range(len(E)):
        assert E[i].T*C+C*E[i]==sp.zeros(C.rows)
        assert F[i].T*C+C*F[i]==sp.zeros(C.rows)
        assert E[i].conjugate().T*H==H*F[i]
        for j in range(len(E)):
            assert comm(E[i],F[j])==(cartans[i] if i==j else sp.zeros(C.rows))
            assert comm(cartans[i],E[j])==A[i,j]*E[j]
            assert comm(cartans[i],F[j])==-A[i,j]*F[j]
            if i!=j:
                value=E[j]
                for _ in range(1-int(A[i,j])):value=comm(E[i],value)
                assert value==sp.zeros(C.rows)
    assert len(set(data['weights']))<=len(data['weights'])
    return dict(dimension=C.rows,Chevalley_relations_exact=True,Serre_relations_exact=True,
                invariant_bilinear_form_exact=True,positive_Hermitian_form_exact=True)


def combine(c,s):
    nc,ns=len(c['weights']),len(s['weights'])
    weights=[a+b for a in c['weights'] for b in s['weights']]
    C=sp.kronecker_product(c['C'],s['C'])
    H=sp.kronecker_product(c['H'],s['H'])
    bar=[];pair=[];norm=[];conjugate=[]
    for i in range(nc*ns):
        nonzero=[j for j in range(nc*ns) if C[i,j]]
        assert len(nonzero)==1
        j=nonzero[0]
        assert weights[j]==tuple(-x for x in weights[i])
        bar.append(j);pair.append(str(C[i,j]));norm.append(str(H[i,i]));conjugate.append(str(H[i,i]/C[j,i]))
    def expansion(matrices):
        result=[]
        for m in matrices:
            result.append({str(i):[[j,str(m[j,i])] for j in range(m.rows) if m[j,i]]
                           for i in range(m.cols) if any(m[:,i])})
        return result
    raise_matrices=[sp.kronecker_product(e,sp.eye(ns)) for e in c['E']]+[sp.kronecker_product(sp.eye(nc),e) for e in s['E']]
    lower_matrices=[sp.kronecker_product(e,sp.eye(ns)) for e in c['F']]+[sp.kronecker_product(sp.eye(nc),e) for e in s['F']]
    return dict(weights=weights,bar=bar,pair=pair,norm=norm,conj=conjugate,
                raising=expansion(raise_matrices),lowering=expansion(lower_matrices))


def export(destination):
    c,v,s=color(),vector(),spinor()
    verification={name:verify(d) for name,d in [('SU3-adjoint',c),('Spin9-vector',v),('Spin9-spinor',s)]}
    simple=[(2,-1,0,0,0,0),(-1,2,0,0,0,0),
            (0,0,2,-2,0,0),(0,0,0,2,-2,0),(0,0,0,0,2,-2),(0,0,0,0,0,2)]
    data=dict(N=3,NX=72,NF=128,SIMPLE=simple,x=combine(c,v),p=combine(c,v),f=combine(c,s),
              verification=verification,color_basis=c['basis'],
              convention='Color basis E12,E23,E13,E21,E32,E31,H=diag(1,-1,0),K=diag(1,1,-2). Exact invariant bilinear pair and compact Hermitian form retained.')
    path=Path(destination)
    path.write_text(json.dumps(data,indent=2),encoding='utf-8')
    return data


if __name__=='__main__':
    import sys
    result=export(sys.argv[1])
    print(json.dumps(result['verification'],indent=2))
