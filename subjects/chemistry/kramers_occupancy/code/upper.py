"""Adaptively choose the occupied hole modes on which to condition."""
import numpy as np
from itertools import combinations as comb
from scipy.sparse import csr_matrix
from functools import lru_cache
from time import monotonic

@lru_cache(None)
def tables(n,h):
    S=np.array(list(comb(range(n),h)))
    T=np.array(list(comb(range(n),h-1)))
    ids=np.zeros(1<<n,int)
    ids[(1<<T).sum(1)]=np.arange(len(T))
    ix=ids[(1<<S).sum(1)[:,None]^(1<<S)]
    return S,ix,len(T)
def work(row):
    start=monotonic()
    v=row["values"][0]
    z=np.array(v["real"])+1j*np.array(v["imag"])
    n=len(row["so_real"])
    h=n-14
    def annihil(x,m):
        S,ix,sz=tables(n,m)
        return csr_matrix(((x[:,None]*(-1.)**np.arange(m)).ravel(),(S.ravel(),ix.ravel())),shape=(n,sz))
    first=annihil(z,h)
    def contract(q):
        y=z
        for j,t in enumerate(q.T):
            mat=first if not j else annihil(y,h-j)
            y=mat.T@t.conj()
        return y
    def tail(y):
        A=np.zeros((n,n),complex)
        ix=np.triu_indices(n,1)
        A[ix]=y
        A-=A.T.copy()
        u,s,w=np.linalg.svd(A)
        return sum(s[4::2]**2),(A-(u[:,:4]*s[:4])@w[:4])[ix]
    def sweep(q):
        obj=tail(contract(q))[0]
        hist=[obj]
        for it in range(12):
            for i in range(h-2):
                R=np.delete(q,i,axis=1)
                L=annihil(contract(R),3)
                for _ in range(12):
                    t=q[:,i]
                    y=L.T@t.conj()
                    f,res=tail(y)
                    grad=L@res.conj()-f*t
                    norm=np.linalg.norm(grad)
                    if norm<1e-8:break
                    g=grad/norm
                    gy=L.T@g.conj()
                    step=min(norm/f,.25)
                    for tries in range(20):
                        val=tail((y+step*gy)/np.sqrt(1+step**2))[0]
                        if val>f:
                            q[:,i]=(t+step*g)/np.sqrt(1+step**2)
                            break
                        step*=.4
                    else:break
                q[:,i]-=R@(R.T.conj()@q[:,i])
                q[:,i]/=np.linalg.norm(q[:,i])
            hist.append(tail(contract(q))[0])
            if hist[-1]-hist[-2]<1e-10:break
        assert np.linalg.norm(q.T.conj()@q-np.eye(h-2))<1e-9
        return dict(seq=hist,real=q.real.tolist(),imag=q.imag.tolist())
    q=np.eye(n,dtype=complex)[:,16:].copy()
    a=sweep(q)
    assert abs(a['seq'][0]-sum(v["weights"][2:]))<1e-9
    # Condition on every pattern of higher virtual holes, then rank-two bounds
    # per branch after identifying the first r-2 valence holes.
    states=tables(n,h)[0]
    masks=(1<<states).sum(1)
    rng=np.random.default_rng(1287)
    def branch(m):
        r=h-m.bit_count()
        idx=np.where((masks>>16)==m)[0]
        if r==2:return sum(v["weights"][2:])
        st=states[idx,:r]
        def score(order):
            s=order[st]
            x=np.sort(s,axis=1)
            sign=(-1.)**sum((s[:,i]>s[:,j]).astype(int) for i in range(r) for j in range(i+1,r))
            _,ids=np.unique((1<<x[:,:-2]).sum(1),return_inverse=True)
            A=np.zeros((ids.max()+1,16,16),complex)
            A[ids,x[:,-2],x[:,-1]]=sign*z[idx]
            A-=A.transpose(0,2,1).copy()
            return np.sum(np.linalg.svd(A,compute_uv=False)[:,4::2]**2)
        return max([score(np.arange(16))]+[score(rng.permutation(16)) for i in range(32 if r<=4 else 3)])
    vals=[branch(m) for m in range(1<<(h-2))]
    return dict(job=row["job"],seconds=monotonic()-start,fit=a,branches=vals)
