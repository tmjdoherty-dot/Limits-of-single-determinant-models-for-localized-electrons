"""Reduced spin-orbit response using only scalar solves, plus independent reference tests."""
import numpy as np
def forecast(row):
    f=np.array(row["f"])
    so=np.array(row["so_real"])+1j*np.array(row["so_imag"])
    g=np.array(row["eri"])
    n=len(so)
    a,b=np.triu_indices(n,1)
    i,j,k,l=a[:,None],b[:,None],a[None,:],b[None,:]
    def lift(h):
        def term(k,l):
            return h[i,k]*(j==l)+h[j,l]*(i==k)
        return term(k,l)-term(l,k)
    def interaction(k,l):
        return g[i//2,k//2,j//2,l//2]*(i%2==k%2)*(j%2==l%2)
    H=lift(-np.kron(f,np.eye(2)))+interaction(k,l)-interaction(l,k)
    e,v=np.linalg.eigh(H)
    z=v[:,0]
    def skew(y):
        A=np.zeros((n,n),complex)
        A[a,b]=y
        return A-A.T

    V=lift(-so.T)
    G=H+V
    def scores(y):
        return np.cumsum(np.linalg.svd(skew(y),compute_uv=False)[:4:2]**2)
    scalar=scores(z)
    if e[1]-e[0]<1e-6:return dict(excluded=True)
    # Intermediate normalization. Energy and response coefficients in a power series.
    basis=[z]
    energy=[e[0]]
    def ritz(B):
        h=B.conj().T@G@B
        y=B@np.linalg.eigh(h)[1][:,0]
        return (scores(y)-scalar).tolist()
    def append(B,w):
        w=w/np.linalg.norm(w)
        for _ in range(2):w-=B@(B.conj().T@w)
        assert np.linalg.norm(w)>1e-10
        return np.column_stack((B,w/np.linalg.norm(w)))
    B=K=z[:,None].astype(complex)
    trials={}
    for m in range(1,8):
        t=V@basis[-1]
        energy.append(z@t)
        for r in range(1,m):t-=energy[r]*basis[m-r]
        x=v[:,1:]@((v[:,1:].T@t)/(e[0]-e[1:]))
        basis.append(x)
        B=append(B,x)
        K=append(K,G@K[:,-1])
        trials[str(m+1)]=[ritz(B),ritz(K)]
    # Reference comparisons only after the reduced predictions.
    errors=[]
    for scale,vv in enumerate(row['values']):
        w,L=np.linalg.eigh(H+scale*V)
        u=L[:,0]
        A=skew(u)
        h=-(np.kron(f,np.eye(2))+scale*so).T
        W=np.einsum('ikjl,kalb->iajb',g,A.reshape(n//2,2,n//2,2),optimize=True).reshape(n,n)
        errors.extend([np.linalg.norm(h@A+A@h.T+W-w[0]*A),abs(w[0]-vv['energy']),abs(w[1]-w[0]-vv['gap'])])
        if vv['gap']>=1e-6:
            errors.append(max(abs(scores(u)-np.cumsum(vv['weights'][:2]))))
    assert max(errors)<1.e-8,max(errors)
    return dict(trials=trials,error=max(errors),energy=np.real(energy).tolist())
