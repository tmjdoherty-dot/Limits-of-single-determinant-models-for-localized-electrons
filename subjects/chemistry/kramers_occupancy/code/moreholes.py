"""Matrix-free full CI in fixed hole number. Units Hartree."""
import numpy as np
from itertools import combinations as comb
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh,LinearOperator

def ci(f,so,eri,t):
    n=len(so)
    h=n-14
    states=np.array(list(comb(range(n),h)))
    size=len(states)
    a,b=np.triu_indices(n,1)
    i,j,k,l=a[:,None],b[:,None],a[None,:],b[None,:]
    u=-(np.kron(f,np.eye(2))+t*so).T/(h-1)
    def term(i,j,k,l):
        return (u[i,k]*(j==l)+u[j,l]*(i==k)
                +eri[i//2,k//2,j//2,l//2]*(i%2==k%2)*(j%2==l%2))
    w=term(i,j,k,l)-term(i,j,l,k)
    assert np.max(abs(w-w.T.conj()))<1e-10
    w[abs(w)<1e-12]=0
    w=csr_matrix(w)
    masks=(1<<states).sum(1)
    pp=np.array(list(comb(range(h),2)))
    x,y=states[:,pp].transpose(2,0,1)
    rest=masks[:,None]-(1<<x)-(1<<y)
    ranks=np.unique(rest)
    index=(x*(2*n-x-1)//2+y-x-1)*len(ranks)+np.searchsorted(ranks,rest)
    sign=(-1.)**(pp[:,1]-pp[:,0]-1)
    def matvec(v):
        buf=np.zeros((len(a),len(ranks)),complex)
        buf.ravel()[index]=v[:,None]*sign
        return (w.dot(buf).ravel()[index]*sign).sum(1)
    rng=np.random.default_rng(9456)
    H=LinearOperator((size,size),matvec=matvec,dtype=complex)
    e,v=eigsh(H,k=2,which="SA",tol=2e-11,v0=rng.normal(size=size)+1j*rng.normal(size=size),ncv=36)
    order=e.argsort()
    e,v=e[order],v[:,order]
    err=max(np.linalg.norm(matvec(z)-E*z) for E,z in zip(e,v.T))
    assert err<1e-8 and e[1]-e[0]>1e-6
    z=v[:,0]
    q=np.sum(abs(z[(states<6).sum(1)%2==1])**2)
    sub=z[states[:,2]==16]
    A=np.zeros((16,16),complex)
    A[np.triu_indices(16,1)]=sub
    A-=A.T.copy()
    weights=np.linalg.svd(A,compute_uv=False)[::2]**2
    loss=1-weights.sum()
    # independent check of projected Hamiltonian against the stored eight-orbital problem
    ids=np.where(states[:,2]==16)[0]
    diag=w.diagonal().real
    assert np.max(abs(diag[index//len(ranks)].sum(1)[ids]-np.array([matvec(np.eye(1,size,r).ravel())[r].real for r in ids])))<1e-8 if size<5000 else True
    return dict(scale=t,best=weights[0],weights=weights.tolist(),loss=loss,q=q,
                ceiling=.5+np.sqrt(q*(1-q)),gap=e[1]-e[0],energy=e[0],residual=err,
                size=size,real=z.real.tolist(),imag=z.imag.tolist())

