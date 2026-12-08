"""2019 BFSS Gaussian-state equations, with an explicit two-time extension.

Reference: Buividovich, Hanada, Schaefer, arXiv:1810.03378,
Eqs. (9), (13), (32)--(40), and Appendix E.
No frozen Hartree background, no bootstrap fitting, no gauge projection.
The unequal-time extension propagates fluctuations with the instantaneous
bosonic quadratic Hamiltonian along each self-consistent trajectory. It is
an additional approximation, not a published Wightman curve from the paper.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
os.environ.setdefault('OMP_NUM_THREADS', '2')
from pathlib import Path
import argparse
import json
import time
import gc
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize, root, brentq
from scipy.integrate import solve_ivp, DOP853
from scipy.sparse import csr_matrix, kron

D = 9
AF = 15.2661
TEMP = 0.5
X2 = 0.392614717122667
ROOT = Path(__file__).resolve().parent


def entropy(f):
    a, b = f + .5, f - .5
    return a * np.log(a) - (b * np.log(b) if b > 0 else 0.)


def thermal_parameters(radius=None):
    """Canonical equivalent of the paper's maximum-S-at-fixed-E construction.

    q=N sigma_xx^0, c=N sigma_xx^c, k=sigma_pp/N. At T=.5 the
    constrained optimum has sigma_pp^c=0. Verify that boundary by KKT.
    Radius-constrained version is a diagnostic, not the native thermal EOS.
    """
    def terms(z):
        q, c = np.exp(z)
        r = q + c
        k = 1 / (4 * q)
        f = np.sqrt(r * k)
        e = D / 2 * (k + (D-1)*r*r) - AF*np.sqrt(c)
        s = D * entropy(f)
        sp = np.log((f+.5)/(f-.5))
        dfq = -c / (8*q*q*f)
        dfc = 1 / (8*q*f)
        grad = np.array([D/2*(-1/(4*q*q)+2*(D-1)*r)-TEMP*D*sp*dfq,
                         D*(D-1)*r-AF/(2*np.sqrt(c))-TEMP*D*sp*dfc])
        return e-TEMP*s, grad*np.array([q,c]), (q,c,k,f,e,s)
    if radius is None:
        sol = minimize(lambda z: terms(z)[:2], np.log([.18,.18]), jac=True,
                       method='BFGS', options={'gtol':1e-10})
        z=root(lambda z:terms(z)[1],sol.x,tol=1e-11).x
        q,c,k,f,e,s=terms(z)[2]
        grad_norm=float(np.max(np.abs(terms(z)[1])))
    else:
        from scipy.optimize import minimize_scalar
        def fixed(q):
            return terms(np.log([q,radius-q]))[0]
        sol=minimize_scalar(fixed,bounds=(radius*1e-5,radius*(1-1e-5)),
                            method='bounded',options={'xatol':1e-14})
        def derivative(q):
            c=radius-q;f=np.sqrt(radius/(4*q))
            return -D/(8*q*q)+AF/(2*np.sqrt(c))+TEMP*D*np.log((f+.5)/(f-.5))*f/(2*q)
        q=brentq(derivative,radius*1e-5,radius*(1-1e-5),xtol=1e-15)
        q,c,k,f,e,s=terms(np.log([q,radius-q]))[2]
        gg=terms(np.log([q,c]))[1]/np.array([q,c])
        grad_norm=float(abs(gg[0]-gg[1]))
    dk = D/2 - TEMP*D*np.log((f+.5)/(f-.5))*(q+c)/(2*f)
    assert dk>=-1e-7, 'Interior momentum optimum must be included'
    return dict(q=float(q),c=float(c),k=float(k),kc=0.,f=float(f),
                radius=float(q+c),energy_per_color=float(e),entropy_per_color=float(s),
                temperature=TEMP,Af=AF,kkt_momentum_derivative=float(dk),
                gradient_residual=grad_norm,radius_constrained=radius is not None)


def su_generators(N):
    ts=[]
    for j in range(N):
        for k in range(j+1,N):
            a=np.zeros((N,N),complex); a[j,k]=a[k,j]=1/np.sqrt(2); ts.append(a)
            a=np.zeros((N,N),complex); a[j,k]=-1j/np.sqrt(2); a[k,j]=1j/np.sqrt(2); ts.append(a)
    for k in range(1,N):
        a=np.zeros((N,N),complex)
        a[np.arange(k),np.arange(k)]=1/np.sqrt(k*(k+1))
        a[k,k]=-k/np.sqrt(k*(k+1)); ts.append(a)
    ts=np.array(ts)
    comm=ts[:,None]@ts[None,:]-ts[None,:]@ts[:,None]
    f=(-1j*np.einsum('aij,bcji->abc',ts,comm)).real
    f[np.abs(f)<1e-13]=0
    return ts,f


def gamma_matrices():
    I=np.eye(2); s1=np.array([[0,1],[1,0]])
    s2=np.array([[0,-1j],[1j,0]]); s3=np.diag([1,-1])
    words=[(s3,I,I,I),(s2,s2,s2,s2),(s2,s2,I,s1),(s2,s2,I,s3),
           (s2,s1,s2,I),(s2,s3,s2,I),(s2,I,s1,s2),(s2,I,s3,s2),(s1,I,I,I)]
    out=[]
    for word in words:
        a=word[0]
        for b in word[1:]:a=np.kron(a,b)
        out.append(a.real)
    return np.array(out)


class GaussianBFSS:
    def __init__(self,N,sparse_color_map=False):
        self.N=N; self.g=N*N-1; self.n=D*self.g; self.nf=16*self.g
        self.ts,self.f=su_generators(N); self.gamma=gamma_matrices()
        # B_ik[a,b]=<ad(X_i)ad(X_k)>[a,b]. Sparse color contraction map.
        if sparse_color_map:
            # f[d,e,b] = -f[b,e,d]: the same tensor contraction without
            # allocating a dense (N^2-1)^4 intermediate.
            self.color_map=csr_matrix((self.g**2,self.g**2))
            for d in range(self.g):
                fd=csr_matrix(self.f[:,:,d])
                self.color_map-=kron(fd,fd,format='csr')
            self.color_map.eliminate_zeros()
        else:
            tensor=np.einsum('acd,deb->abce',self.f,self.f,optimize=True)
            self.color_map=csr_matrix(tensor.reshape(self.g**2,self.g**2))
        self.offset=2*self.n+4*self.n**2
        self.spin_entries=[(np.nonzero(g),g[np.nonzero(g)]) for g in self.gamma]
        self.checks=self.algebra_checks()

    def algebra_checks(self):
        g=self.g
        cas=np.einsum('abc,dbc->ad',self.f,self.f)
        cliff=max(np.max(np.abs(a@b+b@a-2*(i==j)*np.eye(16)))
                  for i,a in enumerate(self.gamma) for j,b in enumerate(self.gamma))
        out=dict(generator_metric=float(np.max(np.abs(np.einsum('aij,bji->ab',self.ts,self.ts)-np.eye(g)))),
                 color_casimir=float(np.max(np.abs(cas-2*self.N*np.eye(g)))),clifford=float(cliff))
        assert max(out.values())<1e-11
        return out

    def adjoints(self,mu):
        return np.einsum('acb,ic->iab',self.f,mu.reshape(D,self.g),optimize=True)

    def fermion_L(self,mu):
        ad=self.adjoints(mu)/np.sqrt(self.N)
        # gamma_i are signed permutation matrices: construct without an nf^2*d temporary.
        l4=np.zeros((self.g,16,self.g,16))
        for i,((a,b),vals) in enumerate(self.spin_entries):
            l4[:,a,:,b]+=ad[i][None,:,:]*vals[:,None,None]
        return l4.reshape(self.nf,self.nf)

    def fermion_force(self,B):
        b4=B.reshape(self.g,16,self.g,16)
        contractions=[]
        for (a,b),vals in self.spin_entries:
            contractions.append(np.einsum('kab,k->ab',b4[:,a,:,b],vals))
        return (.5/np.sqrt(self.N)*np.einsum('acb,iab->ic',self.f,np.array(contractions),optimize=True)).reshape(-1)

    def curvature(self,second):
        blocks=second.reshape(D,self.g,D,self.g).transpose(0,2,1,3).reshape(D*D,self.g*self.g)
        B=(self.color_map@blocks.T).T.reshape(D,D,self.g,self.g)
        k=-B+2*B.swapaxes(0,1)
        total=np.einsum('iiab->ab',B)
        k[np.arange(D),np.arange(D)]-=total
        return k.transpose(0,2,1,3).reshape(self.n,self.n)/self.N

    def unpack(self,y):
        n=self.n; n2=n*n
        mu=y[:n]; pi=y[n:2*n]
        U,V,W,Z=y[2*n:self.offset].reshape(4,n,n)
        B=y[self.offset:].reshape(self.nf,self.nf)
        return mu,pi,U,V,W,Z,B

    def rhs(self,t,y,params):
        mu,pi,U,V,W,Z,B=self.unpack(y)
        q,k0=params['q'],params['k']
        Q=q*(U@U.T)+k0*(V@V.T)
        KG=self.curvature(Q)
        ad=self.adjoints(mu)
        force=np.einsum('jab,jbc,ic->ia',ad,ad,mu.reshape(D,self.g),optimize=True).reshape(-1)/self.N
        dpi=force-KG@mu+self.fermion_force(B)
        K=KG+self.curvature(np.outer(mu,mu))
        L=self.fermion_L(mu)
        LB=L@B
        dB=LB-LB.T # B,L antisymmetric, (LB)^T=B L
        return np.concatenate((pi,dpi,W.ravel(),Z.ravel(),(-K@U).ravel(),(-K@V).ravel(),dB.ravel()))

    def energy(self,y,params):
        mu,pi,U,V,W,Z,B=self.unpack(y)
        q,k0=params['q'],params['k']
        Q=q*U@U.T+k0*V@V.T
        PP=q*W@W.T+k0*Z@Z.T
        ad=self.adjoints(mu)
        fc=np.einsum('jab,jbc,ic->ia',ad,ad,mu.reshape(D,self.g),optimize=True).reshape(-1)/self.N
        km=self.curvature(np.outer(mu,mu)); kg=self.curvature(Q)
        # Gaussian quartic energy: classical + 1/2 Tr(Hessian_class Q)
        # + 1/4 Tr(Hessian_G Q); Euler degree 4 fixes coefficients.
        eb=-mu@fc/4+.5*np.sum(km*Q)+.25*np.sum(kg*Q)
        ef=-.5*np.sum(self.fermion_L(mu)*B)
        return float(.5*(pi@pi+np.trace(PP))+eb+ef)

    def simulate(self,params,seed,rtol=2e-9,atol=2e-11,max_step=.04,stream_output=False):
        rng=np.random.default_rng(seed); n=self.n
        mu0=rng.normal(size=n)*np.sqrt(params['c'])
        pi0=rng.normal(size=n)*np.sqrt(params['kc'])
        L=self.fermion_L(mu0)
        vals,vec=eigh(1j*L,check_finite=False,driver='evd')
        positive=vec[:,vals>0]
        B=(positive@positive.conj().T).imag
        ef0=-.5*np.sum(L*B)
        y0=np.concatenate((mu0,pi0,np.eye(n).ravel(),np.zeros(n*n),np.zeros(n*n),np.eye(n).ravel(),B.ravel()))
        ts=np.linspace(0,.2,41)
        start=time.perf_counter()
        norm=D*self.N*self.N
        raw0=(mu0@mu0+params['q']*n)/norm
        expected0=(1-1/self.N**2)*params['radius']
        values=[];equal=[]
        def observe(y):
            mu,pi,U,V,W,Z,B=self.unpack(y)
            # <delta X(t)delta X(0)^T>=q U-i V/2, preserving the CCR.
            c=(mu@mu0+params['q']*np.trace(U)-.5j*np.trace(V))/norm
            values.append(c-raw0+expected0) # exact-known initial-radius control variate
            eq=(mu@mu+params['q']*np.sum(U*U)+params['k']*np.sum(V*V))/norm
            equal.append(eq-raw0+expected0)
        if stream_output:
            # Same adaptive solver and dense interpolants as solve_ivp; retain
            # only observables instead of 41 full O(N^4) state vectors.
            solver=DOP853(lambda t,y:self.rhs(t,y,params),0.,y0,.2,
                          rtol=rtol,atol=atol,max_step=max_step)
            observe(y0)
            index=1
            while solver.status=='running':
                message=solver.step()
                assert solver.status!='failed',message
                if index<len(ts) and ts[index]<=solver.t:
                    dense=solver.dense_output()
                    while index<len(ts) and ts[index]<=solver.t:
                        observe(dense(ts[index]))
                        index+=1
                    del dense
            assert index==len(ts)
            final_state=solver.y
            nfev=solver.nfev
            del solver
            # OdeSolver's counted RHS closure forms a reference cycle. Large
            # stage arrays otherwise survive across independent trajectories.
            gc.collect()
        else:
            sol=solve_ivp(lambda t,y:self.rhs(t,y,params),(0,.2),y0,method='DOP853',
                          t_eval=ts,rtol=rtol,atol=atol,max_step=max_step)
            assert sol.success,sol.message
            for y in sol.y.T:
                observe(y)
            final_state=sol.y[:,-1]
            nfev=sol.nfev
        e0=self.energy(y0,params); e1=self.energy(final_state,params)
        mu,pi,U,V,W,Z,B1=self.unpack(final_state)
        symp=max(np.max(np.abs(U.T@Z-W.T@V-np.eye(n))),
                 np.max(np.abs(U.T@W-W.T@U)),np.max(np.abs(V.T@Z-Z.T@V)))
        ferm_pure=np.max(np.abs(B1@B1+.25*np.eye(self.nf)))
        dy=self.rhs(0,y0,params)
        dmu,dpi,du,dv,dw,dz,db=self.unpack(dy)
        curvature=(dpi@mu0+params['q']*np.trace(dw))/norm
        initial_K=self.curvature(params['q']*np.eye(n)+np.outer(mu0,mu0))
        imag_cubic=np.trace(initial_K)/(12*norm)
        ferm_second=self.fermion_force((positive@positive.conj().T).imag)@mu0/norm
        boson_second=curvature-ferm_second
        boson_expected=-2*(D-1)*params['radius']**2*(1-1/self.N**2)
        cubic_expected=(D-1)/6*expected0
        uncontrolled=np.array(values)
        # Unbiased controls with analytically known Gaussian expectations.
        # They reduce sampling noise; no bootstrap value is used in these controls.
        values=uncontrolled-(boson_second-boson_expected)*ts**2/2 \
               -1j*(imag_cubic-cubic_expected)*ts**3
        audit=dict(N=self.N,seed=seed,nfev=nfev,seconds=time.perf_counter()-start,
                   stream_output=stream_output,
                   raw_C0=raw0,C0=expected0,Cprime_real=float(pi0@mu0/norm),
                   Cprime_imag=-(1-1/self.N**2)/2,Csecond_real=float(curvature),
                   Csecond_real_controlled=float(boson_expected+ferm_second),
                   boson_second_real=float(boson_second),boson_second_expected=float(boson_expected),
                   stationary_Csecond_real=-float((pi0@pi0+params['k']*n)/norm),
                   imag_cubic=float(imag_cubic),energy_initial=e0,energy_final=e1,
                   energy_relative_drift=abs(e1-e0)/max(1,abs(e0)),symplectic_residual=float(symp),
                   fermion_purity_residual=float(ferm_pure),Af_sample=float(-ef0/self.g/np.sqrt(params['c'])),
                   **self.checks)
        return ts,np.array(values),np.array(equal),audit,uncontrolled


def main():
    p=argparse.ArgumentParser();p.add_argument('--N',type=int,default=3)
    p.add_argument('--samples',type=int,default=1);p.add_argument('--start',type=int,default=0)
    p.add_argument('--mode',choices=['native','matched'],default='native')
    p.add_argument('--tight',action='store_true');p.add_argument('--force',action='store_true');args=p.parse_args()
    out=ROOT/'runs';out.mkdir(exist_ok=True)
    params=thermal_parameters(None if args.mode=='native' else X2)
    (out/f'parameters-{args.mode}.json').write_text(json.dumps(params,indent=2),encoding='utf-8')
    model=GaussianBFSS(args.N)
    for sample in range(args.start,args.start+args.samples):
        tag=f'{args.mode}-N{args.N}-sample{sample:03d}'+('-tight' if args.tight else '')
        path=out/(tag+'.npz')
        if path.exists() and not args.force:continue
        seed=20261011+args.N*10000+sample
        opts=dict(rtol=2e-10,atol=2e-12,max_step=.01) if args.tight else {}
        ts,c,e,audit,uncontrolled=model.simulate(params,seed,**opts)
        np.savez_compressed(path,time=ts,C=c,C_uncontrolled=uncontrolled,equal_time=e)
        (out/(tag+'.json')).write_text(json.dumps(audit,indent=2),encoding='utf-8')
        print(json.dumps(dict(mode=args.mode,sample=sample,**audit)),flush=True)


if __name__=='__main__':main()
