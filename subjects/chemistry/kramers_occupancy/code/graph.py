"""Cross-check parity from independent bond edges and reflection minors."""
from parity import np,json,rng,root,dimers,mix,check
def graph(k,edges,weights):
    p=np.zeros(1<<k)
    p[0]=1
    for (i,j),w in zip(edges,weights):
        flip=2*w*(1-w)
        p=(1-flip)*p+flip*p[np.arange(len(p))^(1<<i)^(1<<j)]
    V=dimers(weights)
    order=np.argsort(np.ravel(edges))
    V=V.reshape(len(order),2,-1)[order].reshape(V.shape)
    sizes=np.bincount(np.ravel(edges)).tolist()
    for a,b in zip(np.cumsum([0]+sizes[:-1]),np.cumsum(sizes)):
        for i in range(a+1,b):mix(V,a,i,rng.uniform())
    d=check(V,sizes)
    assert abs(d['parity']-p[-1])<1e-10
    return dict(edges=edges,weights=weights,**d)
if __name__=="__main__":
    path=root/"data_graph.jsonl"
    old=path.read_text().splitlines() if path.exists() else []
    for k in (4,6,8,10):
        for j in range(3):
            edges=[(i,i+1) for i in range(0,k,2)]*2
            weights=[.5]*(k//2)+rng.uniform(.1,.9,k//2).tolist()
            if j:edges.extend((i,(i+1)%k) for i in range(1,k,2))
            if j==1:weights.extend([.5]*(k//2))
            if j==2:weights=rng.uniform(size=len(edges)).tolist()
            row=graph(k,edges,weights)
            if j<2:assert abs(row['parity']-2.**(-k//2 if not j else 1-k))<1e-10
            if (k//2-2)*3+j>=len(old):
                with path.open('a') as f:print(json.dumps(row),file=f,flush=True)
            print(k,j,row["ratio"])
