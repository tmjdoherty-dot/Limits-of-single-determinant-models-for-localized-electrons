"""Independent ten-electron CI verification from archived integrals, one CPU thread."""
import os
os.environ.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
import itertools,json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
basis=list(itertools.combinations(range(12),10))
lower={s:i for i,s in enumerate(itertools.combinations(range(12),9))}
ann=np.zeros((12,len(lower),66))
for j,s in enumerate(basis):
    for pos,i in enumerate(s):
        ann[i,lower[s[:pos]+s[pos+1:]],j]=(-1)**pos
# D[p,q] = creation(p) annihilation(q)
D=np.einsum("pai,qaj->pqij",ann,ann,optimize=True)
E=D[::2,::2]+D[1::2,1::2]
sector=np.sum(np.array(basis)<6,axis=1)==5
def check(row):
    g=np.array(row["eri"])
    f=np.array(row["f"])
    so=np.array(row["so_real"])+1j*np.array(row["so_imag"])
    assert abs(complex(*row["ratio"])+.5j)<1e-10 and row["err"]<1e-10
    h=f-2*np.einsum("pqrr->pq",g)+np.einsum("prrq->pq",g)
    filled=np.trace(h+f)
    G=(g.reshape(36,36)@E.reshape(36,-1)).reshape(E.shape)
    H=np.einsum("pq,pqij->ij",h-.5*np.einsum("pqqs->ps",g),E)
    H+=.5*np.einsum("pqik,pqkj->ij",E,G,optimize=True)
    spin=np.einsum("pq,pqij->ij",so,D)
    errors=[]
    for a in row["values"]:
        w,v=np.linalg.eigh(H+a["scale"]*spin)
        errors.extend([abs(w[0]-filled-a["energy"]),abs(w[1]-w[0]-a["gap"])])
        if a["gap"]<1.e-7: continue
        occ=np.linalg.eigvalsh(np.einsum("i,pqij,j->pq",v[:,0].conj(),D,v[:,0],optimize=True))
        errors.extend([abs(np.linalg.norm(v[sector,0])**2-a["q"]),np.max(abs(1-occ[::2]-a["weights"]))])
        assert a["tr"]>1-1.e-8 and a["best"]<=a["ceiling"]+1.e-9
    assert max(errors)<1.e-8
    return dict(job=row["job"],max_error=max(errors),clear=min(x["gap"] for x in row["values"])>1e-7)
if __name__=="__main__":
    path=root/"data_spectra.jsonl"
    done={tuple(json.loads(x)["job"]) for x in path.read_text().splitlines()} if path.exists() else set()
    for line in (root/"data_molecule.jsonl").read_text().splitlines():
        d=json.loads(line)
        if tuple(d["job"]) in done: continue
        with path.open("a") as out:
            print(json.dumps(check(d)),file=out,flush=True)
    rows=list(map(json.loads,path.read_text().splitlines()))
    print(len(rows),sum(d["clear"] for d in rows),max(d["max_error"] for d in rows))

