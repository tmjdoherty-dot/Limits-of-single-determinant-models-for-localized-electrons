"""Analytic second-order response of canonical two-hole weights and frozen-space comparison."""
import numpy as np,json
from responses import root
def run(row,seed,ref):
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
    A=skew(z)
    p,u=np.linalg.eigh(A@A.T.conj())
    p,u=p[::-1],u[:,::-1]
    R=(v[:,1:]/(e[0]-e[1:]))@v[:,1:].T
    def tests(S,exact):
        V=lift(-S.T)
        x=R@V@z
        assert abs(z@V@z)<1.e-10
        y=R@V@x-z*(np.vdot(x,x).real/2)
        B,C=skew(x),skew(y)
        D=u.T.conj()@(B@A.T.conj()+A@B.T.conj())@u
        def unitary(a):return u.T.conj()@a@u.conj()
        def coupled(t):
            e1,v1=np.linalg.eigh(H+t*V)
            assert e1[1]-e1[0]>1.e-7
            M=skew(v1[:,0])
            return np.linalg.svd(M,compute_uv=False)[::2]**2,M
        weights,M=coupled(1.)
        delta=np.cumsum(weights[:2]-p[:4:2])
        assert max(abs(delta-exact))<1.e-9
        out=[]
        for r in (2,4):
            q=u[:,:r].T.conj()
            direct=np.linalg.norm(q@B)**2/2
            response=np.vdot(q@A,q@C).real
            rotation=np.sum(abs(D[:r,r:])**2/(p[:r,None]-p[None,r:]))/2
            total=direct+response+rotation
            assert np.linalg.norm(D[:r,:r].trace())<1.e-8
            frozen=(np.linalg.norm(unitary(M)[:r,:r])**2-p[:r].sum())/2
            out.append([total,direct,response,rotation,delta[r//2-1],frozen])
        return np.array(out),coupled
    real,coupled=tests(so,ref["actual"][1:])
    t=.0002
    fd=np.cumsum((coupled(t)[0]+coupled(-t)[0]-2*p[::2])[:2])/(2*t*t)
    err=max(abs(fd-real[:,0]))
    assert err<1e-5,(fd,real)
    rng=np.random.default_rng(seed)
    def rand():
        a,b=np.linalg.qr(rng.standard_normal((3,3)))
        a*=np.sign(np.diag(b))
        a[:,0]*=np.linalg.det(a)
        return a
    zero=np.zeros((3,3))
    rows=[]
    for val in ref["random"]:
        U=np.kron(np.block([[rand(),zero],[zero,rand()]]),np.eye(2))
        rows.append(tests(U@so@U.T,val[1:])[0].tolist())
    return dict(job=row["job"],actual=real.tolist(),fd_error=err,random=rows)
if __name__=="__main__":
    path=root/"data_mechanism.jsonl"
    done={tuple(json.loads(x)["job"]) for x in path.read_text().splitlines()} if path.exists() else set()
    ref={tuple(d["job"]):d for d in map(json.loads,(root/"data_responses.jsonl").read_text().splitlines())}
    for i,d in enumerate(sorted(map(json.loads,(root/"data_molecule.jsonl").read_text().splitlines()),key=lambda d:d["job"])):
        key=tuple(d["job"])
        if key in done or key not in ref:continue
        row=run(d,731+i,ref[key])
        with path.open("a") as out: print(json.dumps(row),file=out,flush=True)
    for d in map(json.loads,path.read_text().splitlines()):
        rnd=np.array(d["random"])
        print(*d["job"],np.array(d["actual"])[1].round(7), (rnd[:,1,:]>0).sum(0),d["fd_error"])

