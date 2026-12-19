"""Neutral dihalogen p shells. Energies in hartree and distances in angstrom."""
import numpy as np
from itertools import combinations
from time import monotonic

pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def spinor(x):
    return sum(np.kron(a,b) for a,b in zip(x,pauli))*(-.5j)

def inverse_root(a):
    w,u=np.linalg.eigh(a)
    assert w[0]>1.e-5
    return (u/np.sqrt(w))@u.T

def solve(f,so,eri,scale):
    # Hole matrix in antisymmetric two-particle space
    h=-(np.kron(f,np.eye(2))+scale*so).T
    n=len(h)
    a,b=np.triu_indices(n,1)
    i,j,k,l=a[:,None],b[:,None],a[None,:],b[None,:]
    def term(i,j,k,l):
        return (h[i,k]*(j==l)+h[j,l]*(i==k)
                +eri[i//2,k//2,j//2,l//2]*(i%2==k%2)*(j%2==l%2))
    H=term(i,j,k,l)-term(i,j,l,k)
    assert np.max(abs(H-H.T.conj()))<1e-9
    w,v=np.linalg.eigh(H)
    assert np.linalg.norm(H@v[:,0]-w[0]*v[:,0])<1e-10
    A=np.zeros_like(h,dtype=complex)
    A[a,b]=v[:,0]
    A-=A.T.copy()
    occ=np.linalg.svd(A,compute_uv=False)**2
    assert np.max(abs(occ[::2]-occ[1::2]))<1e-8
    q=float(np.linalg.norm(A[:6,6:])**2)
    ceiling=.5+np.sqrt(max(0,q*(1-q))) if q>.5 else 1.
    J=np.kron(np.eye(n//2),[[0,1],[-1,0]])
    tr=abs(np.vdot(A,J@A.conj()@J.T))/2
    assert occ[0]<=ceiling+1e-7 or tr<.99999
    return dict(scale=scale,q=q,ceiling=ceiling,best=occ[0],weights=occ[::2].tolist(),
                gap=w[1]-w[0],energy=w[0],tr=tr)

def rhf(m):
    from pyscf import scf
    mf=scf.RHF(m)
    mf.chkfile=None
    mf.conv_tol=1.e-10
    mf.kernel()
    if not mf.converged:
        mf=mf.newton().run()
    assert mf.converged
    return mf

def calculate(e,r,mode="mo"):
    from pyscf import gto,ao2mo
    start=monotonic()
    def build(atoms,charge=0):
        return gto.M(atom=atoms,basis="crenbl",ecp="crenbl",charge=charge,verbose=0)
    atom=build(e+" 0 0 0",-1)
    anion=rhf(atom)
    p=anion.mo_coeff[:,atom.nelectron//2-3:atom.nelectron//2]
    en=anion.mo_energy[atom.nelectron//2-3:atom.nelectron//2]
    assert np.ptp(en)<1e-6
    atomic_so=spinor(p.T@atom.intor("ECPso",comp=3)@p)
    atomic=np.linalg.eigvalsh(atomic_so)
    m=build(f"{e} 0 0 0; {e} 0 0 {r}")
    mf=rhf(m)
    s=mf.get_ovlp()
    nc=m.nelectron//2-5
    core=mf.mo_coeff[:,:nc]
    sub=mf.mo_coeff[:,nc:nc+6 if mode=="mo" else None]
    x=sub.T@s@np.kron(np.eye(2),p)
    c=sub@x@inverse_root(x.T@x)
    assert np.max(abs(c.T@s@c-np.eye(6)))<1e-8
    density=2*(core@core.T+c@c.T)
    f=c.T@(mf.get_hcore()+mf.get_veff(m,density))@c
    raw=m.intor("ECPso",comp=3)
    so=spinor(c.T@raw@c)
    eri=ao2mo.kernel(m,c,compact=False).reshape((6,)*4)
    t=np.vstack(m.sph2spinor_coeff())
    u=spinor(raw).reshape(m.nao,2,m.nao,2).transpose(1,0,3,2).reshape(2*m.nao,-1)
    native=m.intor("ECPso_spinor")
    ratio=np.vdot(native,t.T.conj()@u@t)/np.vdot(native,native)
    err=np.max(abs(t.T.conj()@u@t-native*ratio))
    out=[solve(f,so,eri,a) for a in [0,.5,1,1.5]]
    return dict(job=[e,r,mode],minimum_projection=np.linalg.svd(x,compute_uv=False)[-1],
                atomic=atomic.tolist(),ratio=[ratio.real,ratio.imag],err=err,
                rhf=mf.e_tot,values=out,seconds=monotonic()-start,
                f=f.tolist(),so_real=so.real.tolist(),so_imag=so.imag.tolist(),eri=eri.tolist())


