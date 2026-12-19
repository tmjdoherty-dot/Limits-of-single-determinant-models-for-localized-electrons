"""Direct probabilities, parity Fourier inversion, roots, tilted covariance, and Finner."""
from verify import root,mix,dimers,rng,json,np,itertools
def test(V,sizes,tag):
    n,r=V.shape
    k=len(sizes)
    assert sum(sizes)==n
    group=np.repeat(np.arange(k),sizes)
    masks=np.arange(1<<k)
    bits=(masks[:,None]>>np.arange(k))&1
    U=np.eye(n)-2*V@V.conj().T
    D=np.array([np.linalg.det(U[np.ix_(s,s)]) for s in bits[:,group].astype(bool)])
    assert abs(D.imag).max()<1.e-10
    p=D.real.copy()
    for j in range(k):
        a,b=p.reshape(-1,2,1<<j).transpose(1,0,2)
        a[:],b[:]=(a+b)/2,(a-b)/2
    assert min(p)>-1e-10
    direct=0
    if n<=16:
        rows=np.array(list(itertools.combinations(range(n),r)))
        prob=abs(np.linalg.det(V[rows]))**2
        q=np.bincount(np.bitwise_xor.reduce(1<<group[rows],axis=1),weights=prob,minlength=len(p))
        direct=max(abs(q-p))
        assert direct<1e-10
    p=np.maximum(p,0)
    p/=sum(p)
    counts=np.bincount(bits.sum(1),weights=p,minlength=k+1)
    co=counts[(r%2)::2]
    assert abs(sum(co)-1)<1e-10
    # Inversion of a Poisson-binomial polynomial, including possible deterministic successes.
    factors=np.roots(np.trim_zeros(np.where(co>1e-12,co,0),'b')[::-1])
    if tag=="matched":factors=-np.ones(k//2) # repeated roots, compare exact binomial coefficients below
    assert np.max(abs(factors.imag),initial=0)<2.e-4 and max(factors.real,default=0)<1e-6,(tag,k,factors,co)
    rho=1/(1-factors.real)
    rec=np.array([1.])
    for u in rho:rec=np.convolve(rec,[1-u,u])
    error=max(abs(np.pad(rec,(0,len(co)-len(rec)))-co))
    assert error<1e-7
    local=p@bits
    if tag!='broken':
        assert max(local)<=.5+1e-9 and p[-1]*2**((k+1)//2)<=1+1e-9
    worst=-1
    gap=-1
    atom=-1
    for _ in range(10):
        y=rng.normal(size=k)*1.5
        a=p*np.exp(bits@y)
        a/=a.sum()
        m=a@bits
        C=(bits.T*a)@bits-np.outer(m,m)
        worst=max(worst,max(abs(C).sum(1)-2*C.diagonal()))
        atom=max(atom,max(a-np.sqrt(np.maximum(0,np.where(bits,m,1-m)).prod(1))))
        t=rng.normal(size=k)
        left=np.log(a@np.exp(bits@t))
        right=.5*np.log(1-m+m*np.exp(2*t)).sum()
        gap=max(gap,left-right)
    assert max(gap,worst,atom)<1e-8
    return dict(tag=tag,k=k,r=r,odd=p[-1],direct=direct,root_error=error,tilt=worst,moment=gap,atom=atom,co=co.tolist(),rho=rho.tolist())
def cases():
    for k in (3,4,5,6,7,8,10):
        for j in range(3):
            v=dimers(rng.uniform(.05,.95,k))
            for _ in range(k*5):
                i,l=rng.choice(2*k,2,replace=False)
                mix(v,i,l,rng.uniform(0,3.14))
            yield v,[4]*k,"paired"
        for r in (k,k+1):
            v=np.linalg.qr(rng.normal(size=(2*k,r))+1j*rng.normal(size=(2*k,r)))[0]
            yield v,[2]*k,"broken"
        if k%2==0:
            v=dimers([.5]*(k//2))
            yield v,[2]*k,"matched"
if __name__=="__main__":
    path=root/"data_roots.jsonl"
    old=path.read_text().splitlines() if path.exists() else []
    for i,case in enumerate(cases()):
        row=test(*case)
        if i<len(old):
            assert abs(json.loads(old[i])["odd"]-row["odd"])<1e-10
            continue
        with path.open('a') as f:print(json.dumps(row),file=f,flush=True)
    data=list(map(json.loads,path.read_text().splitlines()))
    print(len(data),{j:max(d[j] for d in data) for j in ('direct','root_error','tilt','moment','atom')})


