def calculate(e):
    from pyscf import gto
    import numpy as np
    out=dict(job=[e])
    for name in ("crenbl","lanl2dz","stuttgart","def2-svp"):
        try:
            ec=gto.basis.load_ecp(name,e)
            mol=gto.M(atom=f"{e} 0 0 0; {e} 0 0 3",basis=name,ecp=name,verbose=0)
            out[name]=[ec[0],max(len(row) for l,a in ec[1] for b in a for row in b),mol.nao, float(np.linalg.norm(mol.intor("ECPso",comp=3))),mol.ao_labels()[:mol.nao//2]]
        except Exception as ex:
            out[name]=str(ex)[:100]
    return out
