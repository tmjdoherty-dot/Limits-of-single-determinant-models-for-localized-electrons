"""Orbital-by-orbital variational lower bounds and an independent electron-space residual."""
import numpy as np
from itertools import combinations as comb
from scipy.sparse import csr_matrix
from time import monotonic

def residual(row,states,z):
    # Ordered electrons are Hodge complements of the hole determinants.
    d=len(row["f"])
    n=2*d
    masks=((1<<n)-1)^(1<<states).sum(1)
    bits=(masks[:,None]>>np.arange(n))&1
    psi=(-1.)**states.sum(1)*z
    ids=np.zeros(1<<n,int)
    ids[masks]=np.arange(len(z))
    phase=(-1.)**(bits.cumsum(1)-bits)
    g=np.array(row["eri"])
    f=np.array(row["f"])
    S=row["job"][-1]*(np.array(row["so_real"])+1j*np.array(row["so_imag"]))
    h=f-2*np.einsum("pqrr->pq",g)+np.einsum("prrq->pq",g)
    E=np.empty((d,d,len(z)),complex)
    one=np.zeros_like(z)
    def jump(p,q):
        if p==q:
            a=np.where(bits[:,p])[0]
            return a,a,1.
        a=np.where((bits[:,p]==0)&(bits[:,q]==1))[0]
        dest=ids[masks[a]^(1<<q)^(1<<p)]
        return a,dest,phase[a,q]*phase[dest,p]
    E.fill(0)
    for p in range(n):
        for q in range(n):
            if p%2!=q%2 and not S[p,q]:continue
            a,b,u=jump(p,q)
            if p%2==q%2:E[p//2,q//2,b]+=u*psi[a]
            one[b]+=S[p,q]*u*psi[a]
    F=(g.reshape(d*d,-1)@E.reshape(d*d,-1)).reshape(E.shape)
    out=one+np.einsum('ij,ijk->k',h-.5*np.einsum('pqqs->ps',g),E)
    for p in range(n):
        for q in range(p%2,n,2):
            a,b,u=jump(p,q)
            out[b]+=.5*u*F[p//2,q//2,a]
    return np.linalg.norm(out-(row["values"][0]["energy"]+np.trace(f+h))*psi)

def work(row):
    start=monotonic()
    v=row["values"][0]
    z=np.array(v["real"])+1j*np.array(v["imag"])
    n=len(row["so_real"])
    h=n-14
    states=np.array(list(comb(range(n),h)))
    err=residual(row,states,z)
    assert err<1e-8,err
    a=np.zeros((16,16),complex)
    a[np.triu_indices(16,1)]=z[states[:,2]==16]
    u,w,_=np.linalg.svd(a-a.T)
    uv=np.eye(n,dtype=complex)
    uv[:16,:16]=u
    init=[uv[:,[j,j+1,*range(16,n)]] for j in (0,2)]
    low=np.array(list(comb(range(n),h-1)))
    ids=np.zeros(1<<n,int)
    ids[(1<<low).sum(1)]=np.arange(len(low))
    index=ids[(1<<states).sum(1)[:,None]^(1<<states)]
    L=csr_matrix(((z[:,None]*(-1.)**np.arange(h-1,-1,-1)).ravel(),(states.ravel(),index.ravel())),shape=(n,len(low)))
    def overlap(q):return np.vdot(np.linalg.det(q[states]),z)
    def optimize(m):
        Q=[q.copy() for q in init[:m]]
        c=[overlap(q) for q in Q]
        seq=[float(np.linalg.norm(c)**2)]
        for iteration in range(10):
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
    fits=[optimize(m) for m in (1,2)]
    return dict(job=row["job"],err=err,seconds=monotonic()-start,fits=fits)

