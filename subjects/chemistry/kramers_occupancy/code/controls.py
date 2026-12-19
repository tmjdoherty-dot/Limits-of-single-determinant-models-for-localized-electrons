"""Fixed-charge controls and spin-sector overlap, independent of the counting formula."""
import itertools
from verify import np, root, json, dimers, mix, verify


def spin(V):
    k=V.shape[1]
    rows=2*np.arange(k)+np.array(list(itertools.product([0,1],repeat=k)))
    return np.linalg.det(V[rows])


def tests():
    for angle in (0,np.pi/12,np.pi/6,np.pi/4,np.pi/2):
        V=dimers([.5,.5])
        mix(V,0,2,angle)
        out=verify(V,4)
        target=(1-(np.sin(angle)*np.cos(angle))**2)/4
        assert out['D']<1e-25 and abs(out['direct']-target)<1e-12
        psi=spin(V)
        assert abs(np.linalg.norm(psi)**2-target)<1e-12
        yield dict(angle=angle,p=out['direct'],theory=target)
    for k in (4,6,8):
        V=dimers([.5]*(k//2))
        psi=spin(V)
        for i in range(k//2):
            # Trace out all other sites. Pair is pure, each constituent maximally mixed.
            m=np.moveaxis(psi.reshape((2,)*k),(2*i,2*i+1),(0,1)).reshape(4,-1)
            rho=m@m.conj().T/np.vdot(psi,psi)
            assert abs(np.trace(rho@rho)-1)<1e-12
            assert np.max(abs(np.trace(rho.reshape(2,2,2,2),axis1=1,axis2=3)-np.eye(2)/2))<1e-12
        overlap=abs(np.vdot(psi/np.linalg.norm(psi),psi))**2
        assert abs(overlap-2**(-k/2))<1e-12
        yield dict(k=k,spin_overlap_squared=float(overlap))
    for i in range(10):
        V=dimers([.5]*3)
        for turn in range(3):
            for a,b in [(0,2),(2,4),(0,4)]:
                mix(V,a,b,(i+1)*np.pi/23)
        out=verify(V,6)
        assert out['D']<1e-25 and out['relative']<1
        yield dict(sample=i,relative=out['relative'],D=out['D'])
    V=np.eye(8)[:,[0,3,4,7]]
    assert np.linalg.norm(spin(V))==1
    yield dict(broken_symmetry=1)


if __name__=='__main__':
    path=root/'data_controls.jsonl'
    done=len(path.read_text().splitlines()) if path.exists() else 0
    with path.open('a') as f:
        for i,out in enumerate(tests()):
            if i>=done:
                print(json.dumps(out),file=f,flush=True)
            print(out)
