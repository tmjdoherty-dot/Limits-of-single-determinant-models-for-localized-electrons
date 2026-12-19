"""Matrix-free full CI in fixed hole number. Units Hartree."""
import numpy as np
from itertools import combinations as comb
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh,LinearOperator

def ci(f,so,eri,t):
    n=len(so)
    h=4
    cut=n-2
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
    sub=z[states[:,2]==cut]
    A=np.zeros((cut,cut),complex)
    A[np.triu_indices(cut,1)]=sub
    A-=A.T.copy()
    weights=np.linalg.svd(A,compute_uv=False)[::2]**2
    loss=1-weights.sum()
    return dict(scale=t,best=weights[0],weights=weights.tolist(),loss=loss,
                gap=e[1]-e[0],energy=e[0],residual=err,size=size,real=z.real.tolist(),imag=z.imag.tolist())

def fit(v,n):
    h=4
    z=np.array(v['real'])+1j*np.array(v['imag'])
    states=np.array(list(comb(range(n),h)))
    cut=n-2
    a=np.zeros((cut,cut),complex)
    a[np.triu_indices(cut,1)]=z[states[:,2]==cut]
    u,w,_=np.linalg.svd(a-a.T)
    uv=np.eye(n,dtype=complex)
    uv[:cut,:cut]=u
    init=[uv[:,[j,j+1,*range(cut,n)]] for j in (0,2)]
    low=np.array(list(comb(range(n),h-1)))
    masks=(1<<low).sum(1)
    order=masks.argsort()
    index=order[np.searchsorted(masks[order],(1<<states).sum(1)[:,None]^(1<<states))]
    L=csr_matrix(((z[:,None]*(-1.)**np.arange(h-1,-1,-1)).ravel(),(states.ravel(),index.ravel())),shape=(n,len(low)))
    def overlap(q):return np.vdot(np.linalg.det(q[states]),z)
    def optimize(m):
        Q=[q.copy() for q in init[:m]]
        c=[overlap(q) for q in Q]
        seq=[float(np.linalg.norm(c)**2)]
        for iteration in range(40):
            for i in range(m):
                for j in range(h):
                    R=np.delete(Q[i],j,axis=1)
                    x=L@np.linalg.det(R[low]).conj()
                    if m==2:
                        B=Q[1-i]
                        M=R.T.conj()@B
                        other=B@np.array([(-1.)**(h-1-k)*np.linalg.det(np.delete(M,k,axis=1)) for k in range(h)])
                        y=x-c[1-i]*other
                        y+=other*(np.vdot(other,y)/(1-np.linalg.norm(other)**2))
                    else:y=x.copy()
                    y-=R@(R.T.conj()@y)
                    Q[i][:,j]=y/np.linalg.norm(y)
                    c[i]=(-1.)**(h-1-j)*np.vdot(Q[i][:,j],x)
            G=np.array([[np.linalg.det(p.T.conj()@q) for q in Q] for p in Q])
            seq.append(np.vdot(c,np.linalg.solve(G,c)).real)
            assert seq[-1]>=seq[-2]-1e-11
            if seq[-1]-seq[-2]<1e-11:break
        assert np.max(abs(np.array([overlap(q) for q in Q])-c))<1e-10
        assert abs(seq[0]-sum(v["weights"][:m]))<1e-9 and seq[-1]<=seq[0]+v["loss"]+1e-9
        return dict(seq=seq,real=np.real(Q).tolist(),imag=np.imag(Q).tolist())
    return [optimize(m) for m in (1,2)]

from frontier import model,monotonic,solve
def calculate(a,b,r):
    from pyscf import ao2mo
    start=monotonic()
    m,mf,s=model(a,b,r)
    o=m.nelectron//2
    en=mf.mo_energy
    d=11 if a==b else 9
    while o>d and en[o-d]-en[o-d-1]<1.e-5:d+=1
    vir=[i for i in range(o,len(en)-1) if min(en[i]-en[i-1],en[i+1]-en[i])>1.e-5][:2]
    assert vir[0]==o
    c=mf.mo_coeff[:,[*range(o-d,o),*vir]]
    cc=np.kron(c,np.eye(2))
    so=cc.T@s@cc
    f=c.T@(mf.get_hcore()+mf.get_veff(m,mf.make_rdm1()+2*c[:,-2:]@c[:,-2:].T))@c
    g=ao2mo.kernel(m,c,compact=False).reshape((d+2,)*4)
    vals=[]
    for t in (0,1):
        v=ci(f,so,g,t)
        v["fits"]=fit(v,len(so))
        h=f-2*g[:,:,-1,-1]+g[:,-1,-1,:]
        v["ref"]=solve(h[:-1,:-1],so[:-2,:-2],g[:-1,:-1,:-1,:-1],t)["weights"]
        vals.append(v)
    return dict(job=[a,b,r],values=vals,seconds=monotonic()-start,skipped=vir[1]-o-1,
            orbital=en[o-d:vir[1]+2].tolist(),f=f.tolist(),eri=g.tolist(),so_real=so.real.tolist(),so_imag=so.imag.tolist())
