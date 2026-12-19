"""Direct complex minors versus grouped half-counts and threshold bounds."""
from verify import np,itertools,root,dimers,mix,rng,json
tol=2.e-10
def cases():
    for k in (1,3,5,7,9):
        yield "odd",dimers([.5]*((k+1)//2)),[1]*k,[1]*k
    for occ in ([.5,.5],[.17,.71]):
        # active pairs (0,1) and (2,3) plus spectator filled pairs 4,5 and empty 6,7
        V=np.zeros((16,8),complex)
        V[:8,:4]=dimers(occ)
        V[8:12,4:]=np.eye(4)
        V=V.reshape(8,2,8)[[0,4,1,6,2,5,3,7]].reshape(16,8)
        for i in range(0,8,2):mix(V,i,i+1,.63)
        yield "balanced" if occ[0]==.5 else "polar",V,[2]*4,[3,1,3,1]
        if occ[0]==.5: yield "odd",V,[2]*3,[3,1,3]
    for j in range(24):
        V=dimers([.5]*4)
        for _ in range(26):
            a,b=rng.choice(8,2,replace=False)
            mix(V,a,b,rng.uniform(0,np.pi))
        sizes,targets=[([3,3],[5,1]),([2,2,2],[1,1,3]),([2,2,2,2],[3,1,1,3]),([3,2,1,1],[3,1,1,1]),([1]*5,[1]*5),([1]*7,[1]*7)][j%6]
        yield "random",V,sizes,targets

def test(V,sizes,targets):
    n,r=V.shape
    k=len(sizes)
    a=np.repeat(np.eye(k+1,dtype=int),sizes+[n//2-sum(sizes)],axis=0)[:,:k]
    rows=np.array(list(itertools.combinations(range(n),r)))
    counts=a[rows//2].sum(1)
    probs=abs(np.linalg.det(V[rows]))**2
    assert abs(probs.sum()-1)<tol
    q=probs[(counts==targets).all(1)].sum()
    parity=probs[(counts%2==1).all(1)].sum()
    # Full homogeneous sample, no bath tracing needed.
    X=np.array(list(itertools.combinations(range(n//2),r//2)))
    p=abs(np.linalg.det(V[(X[:,:,None]*2+[0,1]).reshape(len(X),r)]))
    assert abs(p.sum()-1)<tol
    totals=a[X].sum(1)
    joint=totals[:,None,:]+totals[None,:,:]
    assert abs(p@np.all(joint==targets,axis=2)@p-q)<tol
    assert abs(p@np.all(joint%2,axis=2)@p-parity)<tol
    cuts=totals*2>targets
    flip=p@np.all(cuts[:,None,:]!=cuts[None,:,:],axis=2)@p
    u=p@cuts
    local=np.prod(np.sqrt(2*u*(1-u)))
    sharp=2.**(-((k+1)//2))
    assert q<=flip+tol and flip<=min(local,sharp)+tol
    assert parity<=.5+tol
    return dict(sizes=sizes,targets=targets,q=q,parity=parity,flip=flip,local=local,sharp=sharp)
if __name__=="__main__":
    path=root/"data_shells.jsonl"
    saved=[json.loads(line) for line in path.read_text().splitlines()] if path.exists() else []
    for i,(tag,V,s,t) in enumerate(cases()):
        if i<len(saved):continue
        d=test(V,s,t)
        if tag in ("balanced","odd"):assert abs(d["q"]-d["sharp"])<tol
        if tag in ("balanced","polar"):assert abs(d["q"]-d["local"])<tol
        saved.append(dict(tag=tag,**d))
        with path.open("a") as out: print(json.dumps(saved[-1]),file=out,flush=True)
    print(len(saved),max(d["q"]/d["sharp"] for d in saved if d["tag"]=="random"))
    for d in saved[:10]:print(d)
