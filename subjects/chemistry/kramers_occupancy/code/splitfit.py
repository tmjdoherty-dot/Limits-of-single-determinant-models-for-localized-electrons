"""Improve a span of two four-hole determinants with an analytic projected gradient."""
import numpy as np
from itertools import combinations,permutations
from scipy.optimize import minimize
from time import monotonic
def work(row):
    start=monotonic()
    n=len(row['so_real'])
    st=np.array(list(combinations(range(n),4)))
    # Full antisymmetric tensor. Contract the last two axes once per orbital pair.
    rem=np.array([[j for j in range(4) if j!=i] for i in range(4)])
    def optimize(v,init,angle):
        z=np.array(v['real'])+1j*np.array(v['imag'])
        A=np.zeros((n,)*4,complex)
        for perm in permutations(range(4)):
            sign=(-1)**sum(perm[i]>perm[j] for i,j in combinations(range(4),2))
            A[tuple(st[:,perm].T)]=sign*z
        L=A.reshape(n*n,n*n)
        def evaluate(Q):
            W=Q.conj()
            X=np.empty_like(Q)
            for i in range(2):
                for a,b,c,d in ((0,1,2,3),(2,3,0,1)):
                    M=(L@np.outer(W[i,:,c],W[i,:,d]).ravel()).reshape(n,n)
                    X[i,:,a]=M@W[i,:,b]
                    X[i,:,b]=-M@W[i,:,a]
            h=np.einsum("ina,ina->i",W,X)*.25
            C=W.transpose(0,2,1)[:,None]@Q[None]
            G=np.linalg.det(C)
            coef=np.linalg.solve(G,h)
            cof=np.linalg.det(C[:,:,rem[:,None,:,None],rem[None,:,None,:]])*(-1.)**np.add.outer(np.arange(4),np.arange(4))
            grad=coef.conj()[:,None,None]*(X-np.einsum("j,jnb,ijab->ina",coef,Q,cof))
            return np.vdot(h,coef).real,grad,abs(coef)
        P=np.array(init['real'])+1j*np.array(init['imag'])
        u,s,w=np.linalg.svd(P[0].conj().T@P[1])
        a,b=P[0]@u,P[1]@w.conj().T
        C=(a+b)/np.sqrt(2+2*s)
        D=(a-b)/np.sqrt(2+2*s)
        D/=np.linalg.norm(D)
        def split(t):
            return np.linalg.qr(np.stack([C+t*D,C-t*D]))[0]
        def score(t):
            T=np.column_stack([np.linalg.det(q[st]) for q in split(t)])
            return np.linalg.norm(np.linalg.qr(T)[0].T.conj()@z)**2
        phase=np.exp(1j*angle)
        small=[score(t*phase) for t in (0.002,0.004)]
        Q=split(.25*phase)
        seq=[evaluate(Q)[0]]
        rng=np.random.default_rng(1347)
        err=0
        steps=0
        for epoch in range(6):
            R=np.linalg.qr(Q,mode='complete')[0][:,:,4:]
            scale=evaluate(Q)[2].clip(.01)[:,None,None]
            def chart(x):
                return Q+R@(x.view(complex).reshape(2,n-4,4)/scale)
            def obj(x):
                val,g,_=evaluate(chart(x))
                grad=R.conj().transpose(0,2,1)@g/scale
                return 1-val,-2*grad.ravel().view(float)
            x=np.zeros(16*(n-4))
            if not epoch:
                t=rng.normal(size=len(x))*1.e-5
                direction=rng.normal(size=len(x))
                direction/=np.linalg.norm(direction)
                diff=(obj(t+1e-6*direction)[0]-obj(t-1e-6*direction)[0])/2e-6
                err=abs(diff-obj(t)[1]@direction)
                assert err<1e-7,err
            res=minimize(obj,x,method='L-BFGS-B',jac=True,options=dict(ftol=5.e-16,gtol=1.e-10,maxiter=150,maxcor=20,maxls=40))
            steps+=res.nit
            trial=np.linalg.qr(chart(res.x))[0]
            val,g,_=evaluate(trial)
            T=np.column_stack([np.linalg.det(q[st]) for q in trial])
            direct=np.linalg.norm(np.linalg.qr(T)[0].T.conj()@z)**2
            if direct<seq[-1]:break
            Q=trial
            seq.append(direct)
            if np.linalg.norm(g)<1e-8 or direct-seq[-2]<1e-14:break
        val,g,_=evaluate(Q)
        T=np.column_stack([np.linalg.det(q[st]) for q in Q])
        direct=np.linalg.norm(np.linalg.qr(T)[0].T.conj()@z)**2
        assert abs(seq[-1]-direct)<1e-10
        return dict(small=small,seq=seq,grad=np.linalg.norm(g),steps=steps,err=err,check=abs(val-direct),real=Q.real.tolist(),imag=Q.imag.tolist())
    fits=[]
    for v,init in zip(row["values"],row["init"]):
        trials=[optimize(v,init,j*np.pi/4) for j in range(4)]
        best=max(trials,key=lambda t:t["seq"][-1])
        best["scores"]=[t["seq"][-1] for t in trials]
        best["probe"]=[t["small"] for t in trials]
        best["grads"]=[t["grad"] for t in trials]
        fits.append(best)
    return dict(job=row['job'],seconds=monotonic()-start,fits=fits,err=max(v['err'] for v in fits))

