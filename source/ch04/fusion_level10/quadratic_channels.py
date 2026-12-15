"""Reproduce the SU(3) quadratic channels, projectors, crossing and inequalities."""
import itertools,json
import numpy as np
import sympy as sp
from scipy.optimize import linprog

def verify():
    lam = np.array([
        [[0,1,0],[1,0,0],[0,0,0]], [[0,-1j,0],[1j,0,0],[0,0,0]],
        [[1,0,0],[0,-1,0],[0,0,0]], [[0,0,1],[0,0,0],[1,0,0]],
        [[0,0,-1j],[0,0,0],[1j,0,0]], [[0,0,0],[0,0,1],[0,1,0]],
        [[0,0,0],[0,0,-1j],[0,1j,0]], np.diag([1,1,-2])/np.sqrt(3)
    ], dtype=complex)
    T = lam / np.sqrt(2)
    f = np.empty((8,8,8)); d = f.copy()
    for a,b,c in itertools.product(range(8), repeat=3):
        f[a,b,c] = (np.trace((T[a]@T[b]-T[b]@T[a])@T[c])/(1j*np.sqrt(2))).real
        d[a,b,c] = (np.trace((T[a]@T[b]+T[b]@T[a])@T[c])/np.sqrt(2)).real
    eye = np.eye(8)
    sym = (np.einsum('ac,bd->abcd',eye,eye)+np.einsum('ad,bc->abcd',eye,eye))/2
    anti = (np.einsum('ac,bd->abcd',eye,eye)-np.einsum('ad,bc->abcd',eye,eye))/2
    p1 = np.einsum('ab,cd->abcd',eye,eye)/8
    p8s = np.einsum('abe,cde->abcd',d,d)*3/5
    p8a = np.einsum('abe,cde->abcd',f,f)/3
    pc = [p1,p8s,sym-p1-p8s,p8a,anti-p8a]
    cdim = [1,8,27,8,20]
    for p,dim in zip(pc,cdim):
        m=p.reshape(64,64)
        assert np.max(np.abs(m@m-m)) < 2e-14
        assert abs(np.trace(m)-dim) < 1e-12
    assert np.max(np.abs(sum(pc).reshape(64,64)-np.eye(64))) < 1e-14

    eps = np.zeros((3,3,3))
    for perm in itertools.permutations(range(3)):
        eps[perm] = (-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
    unsym = np.einsum('pqi,ajp,bkq->abijk',eps,T,T)
    E = sum(unsym.transpose((0,1)+tuple(i+2 for i in perm)) for perm in itertools.permutations(range(3)))/6
    E=E.reshape(64,27)
    kappa = np.vdot(E,E).real/10
    p10=E.conj()@E.T/kappa
    assert np.max(np.abs(p10@p10-p10)) < 1e-14
    assert np.max(np.abs(p10+p10.conj()-pc[-1].reshape(64,64))) < 1e-14
    assert np.max(np.abs(p10@p10.conj())) < 1e-14

    eye9=np.eye(9)
    ps=np.einsum('ij,kl->ijkl',eye9,eye9)/9
    pt=(np.einsum('ik,jl->ijkl',eye9,eye9)+np.einsum('il,jk->ijkl',eye9,eye9))/2-ps
    pa=(np.einsum('ik,jl->ijkl',eye9,eye9)-np.einsum('il,jk->ijkl',eye9,eye9))/2
    pr=[ps,pt,pa]
    rat=sp.Rational
    F=sp.Matrix([[rat(1,8),1,rat(27,8),1,rat(5,2)],[rat(1,8),-rat(3,10),rat(27,40),rat(1,2),-1],[rat(1,8),rat(1,5),rat(7,40),-rat(1,3),-rat(1,6)],[rat(1,8),rat(1,2),-rat(9,8),rat(1,2),0],[rat(1,8),-rat(2,5),-rat(9,40),0,rat(1,2)]])
    G=sp.Matrix([[rat(1,9),rat(44,9),4],[rat(1,9),rat(7,18),-rat(1,2)],[rat(1,9),-rat(11,18),rat(1,2)]])
    assert F*F==sp.eye(5) and G*G==sp.eye(3)
    for projectors,dims,quoted in [(pc,cdim,F),(pr,[1,44,36],G)]:
        computed=np.array([[np.einsum('abcd,acbd',p,q)/dim for q in projectors] for p,dim in zip(projectors,dims)])
        assert np.max(np.abs(computed-np.array(quoted,dtype=float))) < 1e-13

    rng=np.random.default_rng(20261216)
    max_error=0.
    for _ in range(5):
        X=rng.normal(size=(8,9)); matrices=np.einsum('ai,ajk->ijk',X,T)
        gram=X.T@X; d1=float(np.trace(gram)**2); d2=float(np.sum(gram*gram))
        V=sum(-np.trace((a@b-b@a)@(a@b-b@a)).real for a in matrices for b in matrices)
        Z=np.einsum('ai,bj->abij',X,X)
        values={(0,0):d1/72,(0,1):(9*d2-d1)/72,(1,0):(-d1+2*d2+V)/45,
                (1,1):(20*d1-4*d2-11*V)/90,(2,0):(3*d1+24*d2-8*V)/360,
                (2,1):(105*d1+111*d2+44*V)/360,(3,2):V/6,(4,2):(3*d1-3*d2-V)/6}
        for (c,j),quoted in values.items():
            norm=float(np.einsum('abij,abcd,ijkl,cdkl->',Z,pc[c],pr[j],Z,optimize=True))
            max_error=max(max_error,abs(norm-quoted)/max(1.,abs(quoted)))
        s1=sum(np.trace(a@a@b@b).real for a in matrices for b in matrices)
        s2=sum(np.trace(a@b@a@b).real for a in matrices for b in matrices)
        assert abs(4*s1+2*s2-d1-2*d2) < 1e-9
    assert max_error < 1e-12
    rows=np.array([[-1,9,0],[-1,2,1],[20,-4,-11],[0,0,1],[3,24,-8],[105,111,44],[3,-3,-1]],float)
    for rr,want in [(rows[:4],[1/9,5,16/9]),(rows,[1/8,1,123/74])]:
        extrema=[]
        for cost in [[1,0],[-1,0],[0,-1]]:
            result=linprog(cost,A_ub=-rr[:,1:],b_ub=rr[:,0],bounds=[(None,None),(None,None)],method='highs')
            assert result.success
            extrema.append(float(np.dot(cost,result.x))* (-1 if -1 in cost else 1))
        assert np.max(np.abs(np.array(extrema)-want)) < 1e-12
    return dict(Passed=True,QuadraticComponents=2628,Channels=9,M1Components=693,AdditionalComponents=1935,CrossingInvolutions=True,ExplicitProjectors=True,ChannelNormIdentities=True,MaximumRelativeError=max_error,FullVOverD1Upper="123/74")

if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
