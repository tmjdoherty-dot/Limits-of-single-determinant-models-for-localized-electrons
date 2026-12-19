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
    W=interaction(k,l)-interaction(l,k)
    def measure(A,E,Ht):
        p,U=np.linalg.eigh(A@A.conj().T)
        P=U[:,-4:]@U[:,-4:].conj().T
        Q=np.eye(n)-P
        left=P@A@P.T
        right=Q@A@Q.T
        assert np.linalg.norm(A-left-right)<1e-8
        src=Q@skew(W@left[a,b])@Q.T
        check=Q@skew((Ht-E*np.eye(len(H)))@right[a,b])@Q.T
        assert np.linalg.norm(src+check)<1.e-9
        F=np.linalg.norm(left)**2/2
        g=np.linalg.norm(src)/np.linalg.norm(left)
        gap=np.linalg.norm(src)/np.linalg.norm(right)
        assert abs(F-1/(1+(g/gap)**2))<1e-10
        ionic=left.copy()
        ionic[:6,6:]=ionic[6:,:6]=0
        atom=Q@skew(W@ionic[a,b])@Q.T
        # antisymmetric pair basis for the discarded natural spinors
        x=U[:,:-4]
        c,d=np.triu_indices(x.shape[1],1)
        T=x[a[:,None],c]*x[b[:,None],d]-x[b[:,None],c]*x[a[:,None],d]
        h0=T.T.conj()@H@T
        ht=T.T.conj()@Ht@T
        s=T.T.conj()@src[a,b]/np.sqrt(F)
        def predict(h,energy):
            b=np.linalg.solve(h-energy*np.eye(len(h)),s)
            return 1/(1+np.linalg.norm(b)**2)
        assert abs(F-predict(ht,E))<1e-10
        return np.array([F,g,gap,np.linalg.norm(ionic)**2/np.linalg.norm(left)**2,
                         np.linalg.norm(atom)/np.linalg.norm(left),np.linalg.norm(src-atom)/np.linalg.norm(left),predict(h0,e[0]),predict(h0,E),np.linalg.eigvalsh(ht)[0]-E,E-e[0]])
    base=measure(A,e[0],H)
    def tests(S,exact):
        V=lift(-S.T)
        def one(t):
            w,y=np.linalg.eigh(H+t*V)
            return measure(skew(y[:,0]),w[0],H+t*V)
        out=one(1.)
        assert abs(out[0]-base[0]-exact[1])<1e-9
        return out,one
    real,one=tests(so,ref["actual"][1:])
    scan=[one(t).tolist() for t in (.05,.1,.25,.5,.75,1,1.5,2)]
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
    return dict(job=row["job"],actual=real.tolist(),base=base.tolist(),scan=scan,random=rows)
if __name__=="__main__":
    path=root/"data_counter.jsonl"
    done={tuple(json.loads(x)["job"]) for x in path.read_text().splitlines()} if path.exists() else set()
    ref={tuple(d["job"]):d for d in map(json.loads,(root/"data_responses.jsonl").read_text().splitlines())}
    for i,d in enumerate(sorted(map(json.loads,(root/"data_molecule.jsonl").read_text().splitlines()),key=lambda d:d["job"])):
        key=tuple(d["job"])
        if key in done or key not in ref:continue
        row=run(d,731+i,ref[key])
        with path.open("a") as out: print(json.dumps(row),file=out,flush=True)
    for d in map(json.loads,path.read_text().splitlines()):
        b=np.array(d["base"])
        vals=np.array(d["random"])
        print(*d["job"],np.array(d["actual"])[6:].round(5), (vals[:,[6,7,0]]>b[0]).sum(0),np.median(vals[:,[6,7,0]]-b[0],axis=0).round(5),(vals[:,8]>b[8]).sum())
