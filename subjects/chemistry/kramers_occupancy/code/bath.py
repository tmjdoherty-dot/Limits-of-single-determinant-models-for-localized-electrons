"""Marginalize one shell of an exhaustive partition without using its parity."""
from lee_yang import np,root,json,cases
def measure(V,sizes,tag):
    n=len(V)
    k=len(sizes)-1
    group=np.repeat(np.arange(k+1),sizes)
    masks=np.arange(1<<k)
    bits=(masks[:,None]>>np.arange(k))&1
    U=np.eye(n)-2*V@V.conj().T
    D=np.array([np.linalg.det(U[np.ix_(s,s)]).real for s in ((masks[:,None]>>group)&1).astype(bool)])
    p=D.copy()
    for j in range(k):
        a,b=p.reshape(-1,2,1<<j).transpose(1,0,2)
        a[:],b[:]=(a+b)/2,(a-b)/2
    m=p@bits
    q=np.bincount(bits.sum(1),weights=p,minlength=k+1)
    if tag!='matched':
        rt=np.roots(q[::-1])
        assert max(rt.real)<1e-8
        edge=max(rt.real)
    else:
        edge=0.
        assert abs(p[-1]-2**(-((k+1)//2)))<1e-10
    if tag!='broken':
        s=group==k
        bath=(1-np.linalg.det(U[np.ix_(s,s)]).real)/2
        upper=np.sqrt(np.prod(m)*(bath if k%2 else 1))
        assert p[-1]<=upper+1e-10 and upper<=2**(-((k+1)//2))+1e-10
    else:upper=np.sqrt(np.prod(m))
    assert p[-1]<=upper+1e-10
    return dict(tag=tag,k=k,q=q.tolist(),edge=edge,upper=upper,all=p[-1])
if __name__=="__main__":
    path=root/"data_bath.jsonl"
    old=path.read_text().splitlines() if path.exists() else []
    for i,case in enumerate(cases()):
        if i<len(old):continue
        row=measure(*case)
        with path.open('a') as f:print(json.dumps(row),file=f,flush=True)
    data=list(map(json.loads,path.read_text().splitlines()))
    print(len(data),max(d['edge'] for d in data if d['tag']!='matched'))
