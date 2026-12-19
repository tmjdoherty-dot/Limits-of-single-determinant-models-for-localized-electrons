"""Parity moments from reflection minors and the covariance budget."""
from verify import dimers,mix,np,rng,root,json
from shells import cases
def check(V,sizes):
    k=len(sizes)
    n=len(V)
    s=np.repeat(np.arange(k+1),np.r_[sizes,n//2-sum(sizes)]*2)
    U=np.eye(n)-2*V@V.conj().T
    def det(A):
        z=np.linalg.det(A)
        assert abs(z.imag)<1e-10 and z.real>=-1e-10
        return z.real
    def moment(mask):
        sub=(mask>>s)&1
        return det(U[np.ix_(sub==1,sub==1)])
    D=np.array([moment(m) for m in range(1<<k)])
    idx=1<<np.arange(k)
    a=D[idx]
    b=D[idx[:,None]^idx]
    C=b-np.outer(a,a)
    budget=np.linalg.eigvalsh(2*np.diag(C.diagonal())-abs(C))[0]
    assert budget>-1.e-9
    x=np.zeros_like(b)
    for i in range(k):
        for j in range(k):
            if i==j:continue
            R=U[np.ix_((s==i)|(s==j),s==i)]
            x[i,j]=det(R.conj().T@R)-a[i]**2
    assert min(1-a*a-x.sum(1))>-1.e-9
    assert (abs(C)-np.diag(C.diagonal())-np.sqrt(abs(x*x.T))).max()<1.e-9
    prob=sum((-1)**m.bit_count()*d for m,d in enumerate(D))/len(D)
    ratio=prob*2**((k+1)//2)
    assert -1e-9<ratio<1+1.e-9
    return dict(k=k,parity=prob,ratio=ratio,mean=a.sum(),budget=budget)
def examples():
    old=list(map(json.loads,(root/"data_shells.jsonl").read_text().splitlines()))
    for d,(_,v,s,t) in zip(old,cases(),strict=True):
        row=check(v,s)
        assert abs(row["parity"]-d["parity"])<1.e-10
        yield dict(tag="replay",**row)
    for k in (4,6,8,10):
        for kind in ("balanced","polar","random","weak"):
            for z in range(4 if k<=8 else 1):
                # Each shell contains two pairs, one from each layer.
                v=dimers(([.5]*(k//2) if kind=="balanced" else rng.random(k//2).tolist())+[1.]*(k//2))
                v=v.reshape(2*k,2,-1)[np.arange(2*k).reshape(2,k).T.ravel()].reshape(4*k,-1)
                if kind=="weak":v=np.eye(4*k,dtype=complex)[:,:2*k]
                for i in range(k):mix(v,2*i,2*i+1,rng.uniform())
                if kind in ("random","weak"):
                    for _ in range(6*k):
                        i,j=rng.choice(2*k,2,replace=False)
                        mix(v,i,j,rng.uniform(0,.05 if kind=="weak" else 3.14))
                row=check(v,[2]*k)
                if kind=="balanced":assert abs(row['ratio']-1)<1e-9
                yield dict(tag=kind,**row)
if __name__=="__main__":
    path=root/"data_parity.jsonl"
    old=path.read_text().splitlines() if path.exists() else []
    for i,row in enumerate(examples()):
        if i>=len(old):
            with path.open('a') as f:print(json.dumps(row),file=f,flush=True)
    data=list(map(json.loads,path.read_text().splitlines()))
    print(len(data),min(d['budget'] for d in data))
    for k in (4,6,8,10):
        print(k,[(d['tag'],round(d['mean'],3),round(d['ratio'],6)) for d in data if d['k']==k and d['tag']!='replay'])
