"""I2 full valence plus optional virtuals. Spinors interleaved by spatial orbital."""
import numpy as np
from molecule import rhf,spinor,inverse_root,solve,monotonic

def calculate(r,mode,d,scale=-1):
    from pyscf import gto,ao2mo
    start=monotonic()
    def build(atoms,charge=0):
        return gto.M(atom=atoms,basis="crenbl",ecp="crenbl",charge=charge,verbose=0)
    atom=build("I 0 0 0",-1)
    anion=rhf(atom)
    occ=atom.nelectron//2
    p=anion.mo_coeff[:,occ-3:occ]
    m=build(f"I 0 0 0; I 0 0 {r}")
    mf=rhf(m)
    s=mf.get_ovlp()
    nc=m.nelectron//2-7
    core=mf.mo_coeff[:,:nc]
    a=mf.mo_coeff[:,nc:nc+2]
    sub=mf.mo_coeff[:,nc+2:nc+8 if mode=="mo" else None]
    x=sub.T@s@np.kron(np.eye(2),p)
    c=np.column_stack((sub@x@inverse_root(x.T@x),a))
    if d>8:
        v=mf.mo_coeff[:,nc+8:nc+d]
        v-=c@(c.T@s@v)
        c=np.column_stack((c,v@inverse_root(v.T@s@v)))
    assert np.max(abs(c.T@s@c-np.eye(d)))<1e-8
    density=2*(core@core.T+c@c.T)
    f=c.T@(mf.get_hcore()+mf.get_veff(m,density))@c
    so=spinor(c.T@m.intor("ECPso",comp=3)@c)
    eri=ao2mo.kernel(m,c,compact=False).reshape((d,)*4)
    if d==8:
        out=[solve(f,so,eri,t) for t in (0,1)]
        for row in out: row['q_p']=row.pop('q')
        ref=[solve(f[:6,:6],so[:12,:12],eri[:6,:6,:6,:6],t)['best'] for t in (0,1)]
    else:
        from moreholes import ci
        out=[ci(f,so,eri,scale)]
        ref=[]
    return dict(job=[r,mode,d,scale],seconds=monotonic()-start,ref=ref,values=out,
                orbital=mf.mo_energy[nc:nc+15].tolist(),f=f.tolist(),
                so_real=so.real.tolist(),so_imag=so.imag.tolist(),eri=eri.tolist())
