"""Exterior variance deficit and state recovery from parity saturation."""
from verify import root,rng,dimers,mix,json,np
def test(k,d,bath,angle):
    x=rng.uniform(.05,.95,(k//2,d))
    x[:,0]=.5
    V=dimers(x.ravel()).reshape(k//2,d,2,2,k*d).transpose(0,2,1,3,4).reshape(2*k*d,-1)
    if bath:V=np.pad(V,((0,2*d),(0,0)))
    n=len(V)
    for i in range(k):
        for j in range(1,d):mix(V,i*d,i*d+j,rng.uniform(0,2))
    for j in range(2*k):
        i,l=rng.choice(n//2,2,replace=False)
        mix(V,i,l,angle*rng.normal())
    P=V@V.conj().T
    U=np.eye(n)-2*P
    ids=np.arange(n)//(2*d)
    masks=np.arange(1<<k)
    bits=(masks[:,None]>>np.arange(k))&1
    moments=np.array([np.linalg.det(U[np.ix_(s,s)]).real for s in ((masks[:,None]>>ids)&1).astype(bool)])
    a=moments[1<<np.arange(k)]
    Q=moments@((-1.)**bits.sum(1))/len(bits)
    assert Q>=-1e-10
    D=-np.log(max(Q,1e-30)*2**(k//2))
    assert D>=-1e-10
    var=k-a.sum()**2+2*moments[bits.sum(1)==2].sum()
    delta=[]
    for i in range(k):
        W=U[:,ids==i]
        x=0
        for j in range(k):
            if j==i:continue
            R=W[(ids==i)|(ids==j)]
            x+=np.linalg.det(R.conj().T@R).real-a[i]**2
        delta.append(1-a[i]**2-x)
    assert min(delta)>-1e-10 and sum(delta)<=2*k-var+1e-9
    blocks=(abs(P.reshape(k+bath,2*d,k+bath,2*d))**2).sum((1,3))
    np.fill_diagonal(blocks,0)
    pairs=(blocks[:k,:k]>.25)
    valid=bool(np.all(pairs.sum(1)==1))
    out=dict(k=k,d=d,bath=bath,angle=angle,D=D,deficit=2*k-var,escape=sum(delta),matching=valid)
    if D<=.03:
        assert 2*k-var<=10.4*D+1e-9 and valid
        assert np.all(pairs.argmax(1)==(np.arange(k)^1))
        C=P*((ids[:,None]//2)==(ids[None,:]//2))
        leakage=np.linalg.norm(P-C)**2
        w,B=np.linalg.eigh(C)
        W=B[:,w>.5]
        assert W.shape==V.shape
        loss=1-abs(np.linalg.det(W.conj().T@V))**2
        assert loss<=leakage+1e-9 and leakage<=8.3*D+1e-9
        out.update(leakage=leakage,loss=loss)
    return out
if __name__=="__main__":
    path=root/"data_shell_stability.jsonl"
    prev=path.read_text().splitlines() if path.exists() else []
    import itertools
    for i,job in enumerate(itertools.product([2,4,6,8],[2,4],[0,1],[0,.005,.02,.04,.08,.2,.7])):
        row=test(*job)
        if i<len(prev):
            assert abs(row["D"]-json.loads(prev[i])["D"])<1e-8
            continue
        with path.open('a') as f:print(json.dumps(row),file=f,flush=True)
    data=list(map(json.loads,path.read_text().splitlines()))
    near=[d for d in data if 'loss' in d]
    print(len(data),len(near),sum(not d['matching'] for d in data))
    print({k:max(d[k]/d["D"] for d in near if d["D"]>1e-9) for k in ["leakage","loss","deficit"]})
