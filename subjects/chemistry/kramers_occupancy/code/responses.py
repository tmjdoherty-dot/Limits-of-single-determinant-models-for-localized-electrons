"""Rotate the SO operator alone. Hold its spectrum and the scalar problem fixed."""
import os
os.environ.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
import numpy as np
from molecule import solve
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
def compare(row,seed):
    rng=np.random.default_rng(seed)
    f=np.array(row["f"])
    so=np.array(row["so_real"])+1j*np.array(row["so_imag"])
    g=np.array(row["eri"])
    base,_,ref,_=row["values"]
    def scores(a):
        return np.array([a["q"],a["best"],sum(a["weights"][:2])])
    def rotate(u):
        s=u@so@u.T.conj()
        assert np.max(abs(np.linalg.eigvalsh(s)-np.linalg.eigvalsh(so)))<1e-10
        a=solve(f,s,g,1.)
        assert a["gap"]>1e-7
        return scores(a)
    from verify import unit
    assert np.max(abs(rotate(np.kron(np.eye(6),unit()))-scores(ref)))<1e-10
    def rand():
        a,b=np.linalg.qr(rng.standard_normal((3,3)))
        a*=np.sign(np.diag(b))
        a[:,0]*=np.linalg.det(a)
        return a
    z=np.zeros((3,3))
    return dict(job=row["job"],actual=(scores(ref)-scores(base)).tolist(),
        random=[(rotate(np.kron(np.block([[rand(),z],[z,rand()]]),np.eye(2)))-scores(base)).tolist() for _ in range(32)])
def main():
    path=root/"data_responses.jsonl"
    done={tuple(json.loads(x)["job"]) for x in path.read_text().splitlines()} if path.exists() else set()
    for i,d in enumerate(sorted(map(json.loads,(root/"data_molecule.jsonl").read_text().splitlines()),key=lambda d:d["job"])):
        if tuple(d["job"][:2]) not in (("I",2.7),("I",3.56),("I",4),("Br",2.3),("Br",3.45)):continue
        if tuple(d["job"]) in done: continue
        with path.open("a") as out:
            print(json.dumps(compare(d,731+i)),file=out,flush=True)
    for r in map(json.loads,path.read_text().splitlines()):
        a,b=np.array(r["actual"]),np.array(r["random"])
        print(*r["job"],a.round(7),np.median(b,axis=0).round(7),(b>=a).sum(axis=0),((b[:,1]<0)&(b[:,2]>0)).sum())
if __name__=="__main__":main()
