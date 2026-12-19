"""Small archived p-shell checks. Recreate rotations in responses.py."""
from compression import forecast,np
from predict import root,json,fid
from molecule import solve
def cases():
    for idx,d in enumerate(sorted(map(json.loads,(root/"data_molecule.jsonl").read_text().splitlines()),key=lambda d:d["job"])):
        s=np.array(d["so_real"])+1j*np.array(d["so_imag"])
        def one(t):
            v=solve(np.array(d["f"]),t,np.array(d["eri"]),1)
            return dict(d,so_real=t.real,so_imag=t.imag,values=[d["values"][0],v])
        yield idx,0,one(s)
        yield idx,-1,one(2*s)
        if tuple(d["job"][:2]) not in (("I",2.7),("I",3.56),("I",4),("Br",2.3),("Br",3.45)):continue
        rng=np.random.default_rng(731+idx)
        def rand():
            a,b=np.linalg.qr(rng.standard_normal((3,3)))
            a*=np.sign(np.diag(b))
            a[:,0]*=np.linalg.det(a)
            return a
        z=np.zeros((3,3))
        for j in range(32):
            u=np.kron(np.block([[rand(),z],[z,rand()]]),np.eye(2))
            yield idx,j+1,one(u@s@u.T)
if __name__=="__main__":
    path=root/"data_stress.jsonl"
    prev=path.read_text().splitlines() if path.exists() else []
    ref={tuple(d["job"]):d for d in map(json.loads,(root/'data_responses.jsonl').read_text().splitlines())}
    for l,(i,j,d) in enumerate(cases()):
        if l<len(prev):continue
        a,b=d["values"]
        delta=np.subtract(fid(b),fid(a))
        if j>0:assert max(abs(delta-ref[tuple(d['job'])]['random'][j-1][1:]))<1e-10
        out=dict(job=d["job"],j=j,delta=delta.tolist(),gap=min(a["gap"],b["gap"]),tr=min(a["tr"],b["tr"]))
        if out['gap']>=1e-6 and out['tr']>=.999:out.update(forecast(d))
        with path.open('a') as f:print(json.dumps(out,allow_nan=False),file=f,flush=True)
    rows=list(map(json.loads,path.read_text().splitlines()))
    for t in (0,-1,1):
        keep=[x for x in rows if np.sign(x['j'])==t and 'trials' in x]
        print(t,len(keep),[(m,[sum(min(np.array(x['delta'])*x['trials'][str(m)][k])>0 for x in keep) for k in (0,1)]) for m in (3,4,5,6,8)])
        print([(x['job'],x['j']) for x in keep if min(np.array(x['delta'])*x['trials']['6'][0])<=0][:4])
