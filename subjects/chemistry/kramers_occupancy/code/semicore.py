"""Scalar RHF plus one-body SOC, fixed orbitals, two-hole frontier model."""
from molecule import np,rhf,spinor,solve,monotonic
def model(a,b,r):
    from pyscf import gto,scf
    atom=f"{a} 0 0 0; {b} 0 0 {r}"
    if a not in ("Th","U"):
        m=gto.M(atom=atom,basis="crenbl",ecp="crenbl",verbose=0)
        mf=rhf(m)
        s=spinor(m.intor("ECPso",comp=3))
    else:
        from pyscf.x2c import x2c
        # Compact subset of contracted ANO-RCC
        bas={}
        for el,keep in [(a,[10,9,6,4,1]),(b,[4,3,2,1])]:
            bas[el]=[[l]+[x[:1+keep[l]] for x in rows] for l,*rows in gto.basis.load("ano",el) if l<len(keep)]
        m=gto.M(atom=atom,basis=bas,charge=2 if a=="U" else 0,verbose=0)
        mf=scf.RHF(m).x2c()
        mf.with_x2c.xuncontract=False
        mf.chkfile=None
        mf.conv_tol=1e-10
        mf.max_cycle=100
        mf.kernel()
        if not mf.converged:mf=mf.newton().run()
        assert mf.converged
        x=x2c.X2C(m)
        x.xuncontract=False
        u=np.vstack(m.sph2spinor_coeff())
        assert np.max(abs(u@u.conj().T-np.eye(len(u))))<1e-9
        H=(u@x.get_hcore()@u.conj().T).reshape(2,m.nao,2,m.nao)
        s=(H-.5*np.einsum("ab,ij->aibj",np.eye(2),np.einsum("aiaj->ij",H))).transpose(1,0,3,2).reshape(len(u),-1)
    return m,mf,s

def calculate(a,b,r):
    from pyscf import ao2mo
    start=monotonic()
    m,mf,s=model(a,b,r)
    o=m.nelectron//2
    en=mf.mo_energy
    d=o
    # lowest isolated virtual (avoid cutting a pi or delta multiplet)
    v=next(i for i in range(o,len(en)-1) if min(en[i]-en[i-1],en[i+1]-en[i])>1e-5)
    c=mf.mo_coeff[:,[*range(o-d,o),v]]
    cc=np.kron(c,np.eye(2))
    so=cc.T@s@cc
    J=np.kron(np.eye(d+1),[[0,1],[-1,0]])
    assert np.max(abs(so-J@so.conj()@J.T))<1e-7
    assert np.max(abs(so-so.conj().T))<1e-7 and np.linalg.norm(so)>1e-6
    f=c.T@(mf.get_hcore()+mf.get_veff(m,mf.make_rdm1()+2*c[:,-1:]@c[:,-1:].T))@c
    g=ao2mo.kernel(m,c,compact=False).reshape((d+1,)*4)
    out=[solve(f,so,g,t) for t in (0,1)]
    row=dict(job=[a,b,r],values=out,seconds=monotonic()-start,nao=m.nao,
        ne=m.nelectron,virtual=v-o,orbital=en[o-d:v+2].tolist(),rhf=mf.e_tot,
        f=f.tolist(),eri=g.tolist(),so_real=so.real.tolist(),so_imag=so.imag.tolist())


    import compression
    row.update(compression.forecast(row))
    row['seconds']=monotonic()-start
    # Integrals reproducible from this job, archive by symmetry.
    import zlib,base64
    ii,jj=np.tril_indices(d+1)
    gg=g[ii[:,None],jj[:,None],ii,jj]
    row["packed"]=base64.b64encode(zlib.compress(gg.astype("<f8").tobytes())).decode()
    del row["eri"]
    return row
