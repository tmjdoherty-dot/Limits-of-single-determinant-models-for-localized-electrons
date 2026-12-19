"""Tiny deterministic checks. From the workspace run python -B subjects/chemistry/kramers_occupancy/code/verify.py"""
import os
os.environ.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
import itertools
import json
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[1]
file = root / "data_checks.jsonl"
rng = np.random.default_rng(41193)
tol = 3e-10


def block(a, b):
    return np.array([[a,b],[-b.conjugate(),a.conjugate()]])


def unit():
    a,b,c,d = rng.standard_normal(4)
    return block(a+1j*b,c+1j*d)/np.linalg.norm([a,b,c,d])


def mix(V,i,j,theta):
    U = unit()
    a,b = slice(2*i,2*i+2), slice(2*j,2*j+2)
    c,s = np.cos(theta),np.sin(theta)
    V[a],V[b] = c*V[a]+s*U@V[b], c*V[b]-s*U.conj().T@V[a]


def dimers(occupations):
    V = np.zeros((4*len(occupations),2*len(occupations)),complex)
    for i,x in enumerate(occupations):
        V[4*i:4*i+4,2*i:2*i+2] = np.vstack((np.sqrt(x)*unit(),np.sqrt(1-x)*unit()))
    return V


def verify(V,k):
    # Independent reference by summing full complex Slater minors in the physical spin basis
    N,r = V.shape
    assert np.allclose(V.conj().T@V,np.eye(r),atol=tol,rtol=0)
    rows = np.array(list(itertools.combinations(range(N),r)))
    good = np.all(np.diff(np.sort(np.where(rows<2*k,rows//2,k),axis=1),axis=1)[:,:k-1]>0,axis=1)
    good &= np.sum(rows<2*k,axis=1)==k
    exact = float(np.sum(abs(np.linalg.det(V[rows[good]]))**2))
    K = V[:2*k]@V[:2*k].conj().T
    n = np.diag(K)[::2].real
    W = np.sum(abs(K[::2].reshape(k,k,2))**2,axis=-1)
    np.fill_diagonal(W,0)
    leak = n*(1-n)-W.sum(1)
    assert leak.min()>-tol
    # Probabilities for auxiliary subsets from the Moore determinant, recovered by
    # square roots of full complex principal column-choice determinants.
    X = np.array(list(itertools.product([0,1],repeat=k)))
    A = np.where(np.repeat(X,2,axis=1)[:,None,:],K,np.eye(2*k)-K)
    p = np.sqrt(np.maximum(0,np.linalg.det(A).real))
    assert abs(p.sum()-1)<tol
    assert np.max(abs(p@X-n))<tol
    joint = float(p@p[::-1])
    assert abs(exact-joint)<tol
    bound = np.prod(np.sqrt(2*n*(1-n)))
    assert joint<=bound+tol
    affinity = np.sqrt(p*p[::-1]).sum()
    H = np.prod((n*(1-n))**.25)
    assert joint<=H*affinity+tol and H*affinity<=bound+tol
    R = joint*2**(k/2)
    D,L = np.sum((n-.5)**2),leak.sum()
    # Exact ties are weak. Keep roundoff at 1/8 from marking two edges strong.
    strong = W>.125+1e-14
    M = np.triu(np.where(strong,0,W),1).sum()
    Y = np.sum((X@W)*X,axis=1)/2
    Z = Y[::-1]
    mu = p@(Y+Z)
    assert R <= p@np.exp(-(Y+Z)/2)+tol
    assert M<=4*mu+D+tol
    assert R*(mu+5)<=5+tol
    assert R<=np.exp(-L)+tol
    assert R<=np.exp(-2*D)+tol
    B = D+L+2*M
    if R>0:
        assert B<=-2.5*np.log(R)+40*(1-R)/R+tol
    if B<.25-tol:
        assert np.all(strong.sum(axis=1)==1)
        err = (.5-np.sqrt(W.max(1))).sum()
        Q = .5*np.eye(2*k,dtype=complex)
        for i,j in zip(*np.where(strong)):
            ix=np.s_[2*i:2*i+2,2*j:2*j+2]
            Q[ix]=K[ix]/(2*np.sqrt(W[i,j]))
        C = V[:2*k]@V[2*k:].conj().T
        assert np.linalg.norm(Q@Q-Q)<tol
        assert abs((np.linalg.norm(K-Q)**2+np.linalg.norm(C)**2)/2-err)<tol
        assert err<=2*B+tol
    return dict(k=k, direct=exact, residual=abs(exact-joint), bound=float(bound),
                relative=float(R), D=float(D), L=float(L), M=float(M), mu=float(mu), B=float(B))


def cases():
    for k in (2,4,6,8):
        yield 'balanced',dimers([.5]*(k//2)),k
        yield 'polar',dimers(np.linspace(.12,.75,k//2)),k
    for i in range(8):
        V=dimers([.5]*3)
        for a,b in itertools.combinations(range(6),2):
            if a//2!=b//2:
                mix(V,a,b,np.pi/4)
        yield 'mixed',V,6
    for i in range(24):
        V=dimers([.5]*3)
        for j in range(20):
            a,b=rng.choice(6,2,replace=False)
            mix(V,a,b,rng.uniform(0,np.pi))
        yield 'random',V,2+i%5
    for theta in (.2,.05,.01,.002):
        for label,j,k in [('internal',2,6),('bath',4,4)]:
            V=dimers([.5]*3)
            mix(V,0,j,theta)
            yield label+'-'+str(theta),V,k
    yield 'odd',dimers([.5]*3),5


def main():
    saved = {json.loads(line)['id']:json.loads(line) for line in file.read_text().splitlines()} if file.exists() else {}
    for i,(tag,V,k) in enumerate(cases()):
        if i in saved:
            continue
        out=verify(V,k)
        if tag in ('balanced','polar'):
            assert abs(out['direct']-out['bound'])<tol
        if tag=='odd':
            assert abs(out['direct']-.125)<tol
        saved[i]=dict(id=i,case=tag,**out)
        with file.open('a') as f:
            print(json.dumps(saved[i]),file=f,flush=True)
    print(len(saved),'checks, maximum residual',max(d['residual'] for d in saved.values()))
    for tag in dict.fromkeys(d['case'] for d in saved.values()):
        group=[d for d in saved.values() if d['case']==tag]
        print(tag,len(group),'max joint/bound',max(d['direct']/d['bound'] for d in group),
              'last R, B', group[-1]['relative'],group[-1]['B'])


if __name__=='__main__':
    main()
